# SPDX-FileCopyrightText: 2023-2026 Jonathan Stollberg
# SPDX-License-Identifier: GPL-3.0-or-later

"""Abaqus model construction and homogenization post-processing."""

import os

import numpy as np

from abaqus import Mdb, mdb, session
from regionToolset import Region
from mesh import MeshNodeArray, MeshElementArray
from abaqusConstants import (THREE_D, TWO_D_PLANAR, DEFORMABLE_BODY, ON, OFF,
                             UNSET, CARTESIAN, N1_COSINES, DURING_ANALYSIS,
                             BEFORE_ANALYSIS, TOTAL, TIME, COMPLETED)
from paraqus.abaqus import OdbReader
from paraqus.writers import BinaryWriter, CollectionWriter

from abqhom.constants import PERIODIC_PAIRS, ELEMENTS_ROTATIONAL_DOFS


def _as_list(value):
    """Return an optional scalar string or iterable as a new list."""

    if value is None:
        return []

    try:
        is_string = isinstance(value, basestring)
    except NameError:
        is_string = isinstance(value, str)

    if is_string:
        return [value]
    return list(value)


class AbaqusRVE(object):
    """
    Abaqus representation of a structural or continuum RVE.

    The class imports a :class:`GmshRVE`, transfers its physical and boundary
    sets, applies macroscopic loading and periodic constraints, and recovers
    effective quantities from the Abaqus output database. By default,
    redundant element copies on secondary periodic boundary entities are
    removed while all nodes are retained so that periodic constraints can
    subsequently be applied. The resulting discretization is an
    ownership-consistent reduced model.

    Constructing an instance initializes a new Abaqus model database through
    ``Mdb()`` and therefore replaces the active in-memory model database.

    Parameters
    ----------
    gmsh_rve : GmshRVE
        Gmsh representation containing the RVE mesh and boundary sets.
    custom_types : mapping of int to str, optional
        Overrides for the default Gmsh-to-Abaqus element-type map.
        Element types with warping degrees of freedom are not supported.
    remove_secondary : bool, optional
        If True, redundant periodic element copies are removed. Setting
        this to False retains the complete periodic representation for
        inspection or visualization, but the resulting unweighted problem
        is not ownership consistent. The default is True.

    Attributes
    ----------
    model_name : str
        The name of the model.
    periodic_mesh : bool
        A flag indicating whether opposite boundary node sets form
        one-to-one periodic pairs.
    model_dimension : SymbolicConstant
        The model dimension. The value can be ``THREE_D`` or
        ``TWO_D_PLANAR``.
    model : Model
        The internal Abaqus representation of the model.
    part : Part
        The internal Abaqus representation of the RVE part.
    instance : PartInstance
        The internal representation of the RVE part in the assembly.
    odb : Odb or None
        The Abaqus output database containing the analysis results, or None
        when no database is open.
    job_name : str
        Name of the most recently submitted job, or the default name before
        the first analysis.

    """

    def __init__(self, gmsh_rve, custom_types=None, remove_secondary=True):
        if gmsh_rve.model_dimension not in {2, 3}:
            raise RuntimeError("Only 2D and 3D models are supported.")
        dim = THREE_D if gmsh_rve.model_dimension == 3 else TWO_D_PLANAR
        custom_types = {} if custom_types is None else dict(custom_types)

        # Abaqus cannot import the in-memory Gmsh model directly. Use an
        # intermediate input file for the mesh and connectivity transfer.
        input_file = gmsh_rve.write_abaqus_input(custom_types=custom_types)

        # Start from a fresh model database so names and objects from a
        # previously constructed RVE cannot leak into the new model.
        Mdb()
        default_model = mdb.models.keys()[0]
        mdb.ModelFromInputFile(name=gmsh_rve.model_name,
                               inputFileName=input_file)
        del mdb.models[default_model]

        self._model_name = gmsh_rve.model_name
        self._periodic_mesh = gmsh_rve.periodic_mesh
        self._model_dimension = dim
        self._bc_initialized = False
        self._macroscopic_controls = []
        self._model = mdb.models[self._model_name]
        self._part = self._model.parts[self._model_name]
        self._instance = None
        self._odb = None
        self._job_name = None
        self._job_count = 0
        self._section_radius = {}

        # Preserve the geometric cell bounds before entering the Abaqus data
        # model, where only the imported mesh remains available.
        self._bounding_box = tuple(
            float(v) for v in gmsh_rve.get_bounding_box_from_points())

        # Set the correct modeling space
        self._part.setValues(space=dim)

        # Add node sets
        if "ALL_NODES" not in gmsh_rve.node_sets:
            gmsh_rve.build_node_sets()
        self._add_node_sets(gmsh_rve.node_sets)

        # Add element sets
        if "ALL_ELEMENTS" not in gmsh_rve.element_sets:
            gmsh_rve.build_element_sets()
        self._add_element_sets(gmsh_rve.element_sets)

        # Record the element-supported nodal DOFs before periodic element
        # copies are removed. This retains the original structural trace for
        # the subsequent construction of periodic rotational constraints.
        self._unreduced_element_types = self._collect_element_types()
        self._unreduced_node_element_types = (
            self._collect_node_element_types())

        # Remove redundant periodic copies while retaining their nodes
        has_periodic_reduction = (gmsh_rve.periodic_boundary
                                  or self.periodic_mesh)
        if (remove_secondary and has_periodic_reduction
                and "ELSET_SECONDARY_ELEMENTS" in self.part.sets):
            self.part.deleteElement(
                elements=self.part.sets["ELSET_SECONDARY_ELEMENTS"],
                deleteUnreferencedNodes=OFF)

        # Add part instance to the assembly
        assembly = self.model.rootAssembly
        assembly.DatumCsysByDefault(CARTESIAN)
        self._instance = assembly.Instance(name=self._model_name,
                                           part=self._part,
                                           dependent=ON)

    def __str__(self):
        dim = 3 if self.model_dimension == THREE_D else 2
        descr = "AbaqusRVE '{}'\n".format(self.model_name)
        descr += "\tmodel dimension       : {}\n".format(dim)
        descr += "\t# steps               : {}\n".format(
            len(self.model.steps))
        descr += "\t# constraints         : {}\n".format(
            len(self.model.constraints))
        descr += "\t# boundary conditions : {}\n".format(
            len(self.model.boundaryConditions))
        descr += "\t# load conditions     : {}".format(len(self.model.loads))
        return descr

    def __repr__(self):
        return self.__str__()

    @property
    def model_name(self):
        """
        The internal name of the Abaqus model.

        Returns
        -------
        str
            The model name.

        """

        return self._model_name

    @property
    def periodic_mesh(self):
        """
        Whether opposite boundary node sets form periodic pairs.

        Returns
        -------
        bool
            True if the boundary nodes can be paired one to one, False
            otherwise.

        """

        return self._periodic_mesh

    @property
    def model_dimension(self):
        """
        The geometric dimension of the Abaqus model.

        Returns
        -------
        SymbolicConstant
            The dimension, i.e. THREE_D or TWO_D_PLANAR.

        """

        return self._model_dimension

    @property
    def model(self):
        """
        The internal Abaqus representation of the model.

        Returns
        -------
        Model
            The Abaqus model.

        """

        return self._model

    @property
    def part(self):
        """
        The internal Abaqus representation of the RVE part.

        Returns
        -------
        Part
            The RVE Abaqus part.

        """

        return self._part

    @property
    def instance(self):
        """
        The internal Abaqus representation of the RVE part instance.

        Returns
        -------
        PartInstance
            The RVE Abaqus part instance.

        """

        return self._instance

    @property
    def odb(self):
        """
        The Abaqus output database containing the analysis results.

        Returns
        -------
        Odb or None
            The open output database, or None.

        """
        return self._odb

    @property
    def job_name(self):
        """
        Name of the most recently submitted Abaqus job.

        Before the first analysis, the default name ``JOB_<model>`` is
        returned. Repeated analyses receive a numeric suffix to avoid reuse
        of solver resources associated with an earlier job.

        Returns
        -------
        str
            The current Abaqus job name.

        """

        name = getattr(self, "_job_name", None)
        return name if name is not None else "JOB_" + self.model_name

    def _add_node_sets(self, node_sets):
        """Add the supplied node sets to the Abaqus model."""

        for set_name, set_items in node_sets.items():
            set_name = "NSET_" + str(set_name)
            set_items = [int(i) for i in set_items]

            # Sets must be unsorted to not break ordering for periodic BCs
            if len(set_items) > 0:
                self.part.SetFromNodeLabels(name=set_name,
                                            nodeLabels=set_items,
                                            unsorted=True)

    def _add_element_sets(self, element_sets):
        """Add the supplied element sets to the Abaqus model."""

        for set_name, set_items in element_sets.items():
            set_name = "ELSET_" + str(set_name)
            set_items = [int(i) for i in set_items]

            if len(set_items) > 0:
                self.part.SetFromElementLabels(name=set_name,
                                               elementLabels=set_items)

    def get_bounding_box(self):
        """
        Return the geometric bounding box of the RVE.

        The bounds are stored at construction from the Gmsh geometry or,
        for a pre-built discrete mesh, from its nodal coordinates.

        Returns
        -------
        x_min : float
            The minimum x-value of the bounding box.
        y_min : float
            The minimum y-value of the bounding box.
        z_min : float
            The minimum z-value of the bounding box.
        x_max : float
            The maximum x-value of the bounding box.
        y_max : float
            The maximum y-value of the bounding box.
        z_max : float
            The maximum z-value of the bounding box.

        """

        x_min, y_min, z_min, x_max, y_max, z_max = self._bounding_box
        return x_min, y_min, z_min, x_max, y_max, z_max

    def get_volume(self):
        r"""
        Return the reference-cell measure :math:`V=|\Omega_0|`.

        Returns
        -------
        float
            Reference-cell volume in 3D or area per unit out-of-plane
            thickness in 2D.

        """

        bounding_box = np.array(self.get_bounding_box()).reshape(2, -1)
        delta = bounding_box[1] - bounding_box[0]
        if self.model_dimension == TWO_D_PLANAR:
            delta[-1] = 1.0
        return float(np.prod(delta))

    def _collect_element_types(self):
        """Return the names of all element types in the part mesh."""

        all_elements = self.part.sets["ELSET_ALL_ELEMENTS"].elements
        element_types = {str(element.type) for element in all_elements}
        return element_types

    def _collect_node_element_types(self):
        """Map each node label to the types of its attached elements."""

        # Abaqus element connectivity stores zero-based node-array indices,
        # whereas sets and output databases identify nodes by their labels.
        node_element_types = {}
        for element in self.part.elements:
            element_type = str(element.type)
            for index in element.connectivity:
                label = self.part.nodes[index].label
                node_element_types.setdefault(label, set()).add(element_type)
        return node_element_types

    def _embedded_region_nodes(self):
        """Return labels of nodes tied by embedded-region constraints."""

        labels = set()
        for name in self.model.constraints.keys():
            constraint = self.model.constraints[name]
            if constraint.__class__.__name__ != "EmbeddedRegion":
                continue

            # Abaqus stores the referenced part-set name as the first entry
            # of the embedded-region descriptor.
            set_name = constraint.embeddedRegion[0]
            if set_name in self.part.sets:
                labels.update(n.label for n in self.part.sets[set_name].nodes)

        return labels

    def _add_tabular_amplitude(self, time_history, value_history, name):
        """Create a total-time tabular amplitude from scalar history data."""

        data = tuple(zip(time_history, value_history))
        self.model.TabularAmplitude(name=name, timeSpan=TOTAL, data=data)

    def _add_scalar_displacement_history(self, time_history, value_history,
                                         region, step_name, name, dof):
        """Prescribe one translational DOF through a tabular amplitude."""

        self._add_tabular_amplitude(time_history, value_history, name)

        # The unit boundary-condition value is scaled by the amplitude.
        displacement = [UNSET, UNSET, UNSET]
        displacement[dof - 1] = 1.0
        self.model.DisplacementBC(
            name=name, createStepName=step_name, region=region,
            amplitude=name, u1=displacement[0],
            u2=displacement[1], u3=displacement[2])

    def _add_scalar_force_history(self, time_history, value_history, region,
                                  step_name, name, dof):
        """Load one translational DOF through a tabular amplitude."""

        self._add_tabular_amplitude(time_history, value_history, name)

        # The unit concentrated-force value is scaled by the amplitude.
        force = [UNSET, UNSET, UNSET]
        force[dof - 1] = 1.0
        self.model.ConcentratedForce(
            name=name, createStepName=step_name, region=region,
            amplitude=name, cf1=force[0], cf2=force[1],
            cf3=force[2])

    def _create_reference_point(self, point_name):
        """Create a reference-point instance and return its region and set."""

        # A separate part gives the reference point a stable qualified set
        # name that can be used directly in multi-point equations.
        part = self.model.Part(dimensionality=self.model_dimension,
                               name=point_name, type=DEFORMABLE_BODY)
        point = part.ReferencePoint(point=(0.0, 0.0, 0.0))
        part.Set(name="REFERENCE_POINT",
                 referencePoints=[part.referencePoints[point.id]])
        instance = self.model.rootAssembly.Instance(
            name=point_name, part=part, dependent=ON)
        region = instance.sets["REFERENCE_POINT"]
        qualified_set = point_name + ".REFERENCE_POINT"
        return region, qualified_set

    def _macroscopic_gradient_basis(self):
        """Return the tensor basis for the displacement-gradient controls."""

        dim = 3 if self.model_dimension == THREE_D else 2
        basis = []
        for row in range(dim):
            for column in range(dim):
                tensor = np.zeros((dim, dim))
                tensor[row, column] = 1.0
                basis.append(tensor)
        return basis

    def _macroscopic_stress_control_basis(self, finite_strain):
        """Return the symmetric or rotation-fixed stress-control basis."""

        dim = 3 if self.model_dimension == THREE_D else 2
        components = ([(0, 0), (1, 1), (2, 2),
                       (1, 2), (0, 2), (0, 1)]
                      if dim == 3 else [(0, 0), (1, 1), (0, 1)])
        basis = []
        for row, column in components:
            tensor = np.zeros((dim, dim))

            # A small-strain shear control stores the engineering shear and
            # therefore contributes one half to each symmetric tensor entry.
            # At finite strain, one upper-triangular gradient entry is the
            # independent control itself.
            tensor[row, column] = (
                1.0 if finite_strain or row == column else 0.5)
            if not finite_strain:
                tensor[column, row] = tensor[row, column]
            basis.append(tensor)
        return basis

    def _contract_tensor_history(self, tensors, basis):
        """Double-contract a tensor history with each supplied basis tensor."""

        dim = 3 if self.model_dimension == THREE_D else 2
        components = []
        for tensor in tensors:
            components.append([
                np.sum(tensor[:dim, :dim]*basis_tensor)
                for basis_tensor in basis
            ])
        return np.asarray(components)

    def _create_macroscopic_controls(self, basis):
        """Create scalar control DOFs associated with tensor basis terms."""

        dim = 3 if self.model_dimension == THREE_D else 2
        controls = []
        reference_points = []

        # Pack the scalar controls into the translational DOFs of as few
        # reference points as possible. Each control stores the tensor by
        # which its scalar value contributes to the macroscopic kinematics.
        for index, tensor in enumerate(basis):
            point_index = index//dim
            dof = index % dim + 1
            if point_index == len(reference_points):
                point_name = "REFERENCE_POINT_MACRO_{}".format(
                    point_index + 1)
                region, set_name = self._create_reference_point(point_name)
                reference_points.append((point_name, region, set_name))
            point_name, region, set_name = reference_points[point_index]
            controls.append({
                "basis": tensor,
                "dof": dof,
                "instance": point_name,
                "region": region,
                "set": set_name,
            })

        return controls

    def _apply_macroscopic_gradient_history(self, controls, time_history,
                                            gradient_history,
                                            initialization_step):
        """Apply a displacement-gradient history to the control DOFs."""

        basis = [control["basis"] for control in controls]
        component_history = self._contract_tensor_history(
            gradient_history, basis)
        for index, control in enumerate(controls):
            name = "DIRICHLET_MACRO_{}".format(index + 1)
            self._add_scalar_displacement_history(
                time_history, component_history[:, index],
                control["region"], initialization_step, name, control["dof"])

    def _add_periodic_anchor(self, controls, fixed_node, initialization_step):
        """Set the displacement fluctuation to zero at the anchor node."""

        anchor_region, anchor_node = self.select_rigid_body_anchor(fixed_node)
        set_name = "NSET_PERIODIC_ANCHOR_{}".format(anchor_node.label)
        if set_name not in self.part.sets:
            self.part.SetFromNodeLabels(
                name=set_name, nodeLabels=[anchor_node.label], unsorted=True)
        qualified_set = self.model_name + "." + set_name
        coordinates = np.asarray(anchor_node.coordinates, dtype=float)
        dim = 3 if self.model_dimension == THREE_D else 2

        # Enforcing u_a = H X_a fixes the arbitrary translation while keeping
        # the macroscopic control variables independent.
        for row in range(dim):
            terms = [[1.0, qualified_set, row + 1]]
            for control in controls:
                coefficient = -float(np.dot(
                    control["basis"][row], coordinates[:dim]))
                if coefficient != 0.0:
                    terms.append(
                        [coefficient, control["set"], control["dof"]])
            name = "PBC_ANCHOR_{}".format(row + 1)
            if len(terms) > 1:
                self.model.Equation(name=name, terms=terms)
            else:
                # If the affine anchor displacement is identically zero,
                # Abaqus would reject the resulting single-term equation.
                displacement = [UNSET, UNSET, UNSET]
                displacement[row] = 0.0
                self.model.DisplacementBC(
                    name="DIRICHLET_" + name,
                    createStepName=initialization_step,
                    region=anchor_region,
                    u1=displacement[0], u2=displacement[1],
                    u3=displacement[2])

    def _add_periodic_translations(self, controls):
        """Couple periodic translations to shared macroscopic controls."""

        rve_sets = self.instance.sets
        dim = 3 if self.model_dimension == THREE_D else 2
        embedded = self._embedded_region_nodes()

        for secondary, primary in PERIODIC_PAIRS.items():
            pair_sets = self._independent_periodic_sets(
                secondary, primary, embedded)
            if pair_sets is None:
                continue
            secondary_set, primary_set = pair_sets

            # Every node pair in an entity group has the same translation
            # vector, so the first pair defines the equation coefficients.
            x_primary = np.asarray(
                rve_sets["NSET_" + primary].nodes[0].coordinates,
                dtype=float)
            x_secondary = np.asarray(
                rve_sets["NSET_" + secondary].nodes[0].coordinates,
                dtype=float)
            delta_x = x_secondary[:dim] - x_primary[:dim]

            base_name = self.model_name + "."
            for row in range(dim):
                terms = [[1.0, base_name + secondary_set, row + 1],
                         [-1.0, base_name + primary_set, row + 1]]
                for control in controls:
                    coefficient = -float(np.dot(
                        control["basis"][row], delta_x))
                    if coefficient != 0.0:
                        terms.append(
                            [coefficient, control["set"], control["dof"]])
                self.model.Equation(
                    name="PBC_{}_{}_{}".format(
                        primary, secondary, row + 1), terms=terms)

    def _initialize_periodic_controls(self, initialization_step, basis,
                                      fixed_node):
        """Create the shared controls and periodic constraints."""

        if not self.periodic_mesh:
            raise RuntimeError("The mesh is not suitable for periodic BCs.")

        controls = self._create_macroscopic_controls(basis)
        self._add_periodic_anchor(controls, fixed_node, initialization_step)
        self._add_periodic_translations(controls)
        self._periodic_boundary_rotations()
        return controls

    def _clear_boundary_conditions(self):
        """Remove boundary conditions and constraints created by this class."""

        model = self.model
        assembly = model.rootAssembly

        # Restrict cleanup to the naming prefixes owned by AbaqusRVE. User
        # loads, constraints, and amplitudes remain untouched.
        for name in list(model.boundaryConditions.keys()):
            if name.startswith("DIRICHLET"):
                del model.boundaryConditions[name]
        for name in list(model.loads.keys()):
            if name.startswith("MACROSCOPIC_STRESS"):
                del model.loads[name]
        for name in list(model.amplitudes.keys()):
            if (name.startswith("DIRICHLET")
                    or name.startswith("MACROSCOPIC_STRESS")):
                del model.amplitudes[name]
        for name in list(model.constraints.keys()):
            if name.startswith("PBC_") or name.startswith("AFFINE_"):
                del model.constraints[name]
        for name in list(assembly.instances.keys()):
            if name.startswith("REFERENCE_POINT_"):
                del assembly.instances[name]
        for name in list(model.parts.keys()):
            if name.startswith("REFERENCE_POINT_"):
                del model.parts[name]

        self._bc_initialized = False
        self._macroscopic_controls = []

    def apply_affine_displacement_bc(self, initialization_step,
                                     displacement_gradient_history):
        r"""
        Apply affine displacement boundary conditions.

        Every boundary node is prescribed according to

        .. math::
            \boldsymbol{u}(\boldsymbol{X},\tau)
            =\bar{\boldsymbol{H}}(\tau)\boldsymbol{X},

        where :math:`\bar{\boldsymbol{H}}=\bar{\boldsymbol{F}}-\boldsymbol{I}`.
        For geometrically linear strain loading, the skew part is set to zero
        and :math:`\bar{\boldsymbol{H}}=\bar{\boldsymbol{\varepsilon}}`.
        The history uses total analysis time, not step time, because the
        boundary conditions propagate to subsequent steps.

        Elements with rotational degrees of freedom, such as beams and
        shells, are not supported by the affine displacement boundary
        conditions.

        Parameters
        ----------
        initialization_step : str
            The name of the step in which the boundary conditions are
            initialized.
        displacement_gradient_history : LoadHistory
            History of the macroscopic displacement gradient
            :math:`\bar{\boldsymbol{H}}(\tau)`.

        """

        if self._bc_initialized:
            self._clear_boundary_conditions()

        # Rotational DOFs (beams and shells) are not supported: the
        # consistent boundary rotation depends on the macroscopic
        # rotation, which is only defined once a macroscopic
        # rotation/curvature model is fixed. Use periodic BCs instead.
        if len(self._collect_element_types() & ELEMENTS_ROTATIONAL_DOFS) > 0:
            raise NotImplementedError(
                "Affine displacement boundary conditions are not supported "
                "for elements with rotational degrees of freedom "
                "(beams and shells). Please use periodic "
                "boundary conditions instead.")

        time_history = displacement_gradient_history.time_data
        displacement_gradients = displacement_gradient_history.load_data
        dim = 3 if self.model_dimension == THREE_D else 2

        basis = self._macroscopic_gradient_basis()
        controls = self._create_macroscopic_controls(basis)

        # Prescribe the same macroscopic controls used by periodic
        # displacement loading. Sharing this representation also provides a
        # common recovery path for the deformation gradient.
        self._apply_macroscopic_gradient_history(
            controls, time_history, displacement_gradients,
            initialization_step)

        # Couple each boundary translation to the control-point values. The
        # basis contraction evaluates u = H X at the corresponding node.
        boundary_nodes = self.instance.sets["NSET_BOUNDARY_NODES"]
        for node in boundary_nodes.nodes:
            node_set = "NSET_AFFINE_NODE_{}".format(node.label)
            if node_set not in self.part.sets:
                self.part.SetFromNodeLabels(
                    name=node_set, nodeLabels=[node.label], unsorted=True)
            qualified_node_set = self.model_name + "." + node_set
            coordinates = np.asarray(node.coordinates[:dim], dtype=float)
            for row in range(dim):
                terms = [[1.0, qualified_node_set, row + 1]]
                for control in controls:
                    coefficient = -float(np.dot(
                        control["basis"][row], coordinates))
                    if coefficient != 0.0:
                        terms.append([coefficient, control["set"],
                                      control["dof"]])
                self.model.Equation(
                    name="AFFINE_{}_{}".format(node.label, row + 1),
                    terms=terms)

        self._bc_initialized = True
        self._macroscopic_controls = controls

    def apply_periodic_displacement_bc(self, initialization_step,
                                       displacement_gradient_history,
                                       fixed_node=None):
        r"""
        Apply displacement-controlled periodic boundary conditions.

        For every primary--secondary node pair :math:`(p,s)` separated by
        the cell translation :math:`\Delta\boldsymbol{X}^{g}`, the method
        enforces

        .. math::
            \boldsymbol{u}_{s}(\tau)-\boldsymbol{u}_{p}(\tau)
            =\bar{\boldsymbol{H}}(\tau)\Delta\boldsymbol{X}^{g}.

        Here :math:`\bar{\boldsymbol{H}}=\bar{\boldsymbol{F}}-\boldsymbol{I}`,
        with :math:`\bar{\boldsymbol{H}}=\bar{\boldsymbol{\varepsilon}}` for
        geometrically linear strain loading. Nodes carrying rotational
        degrees of freedom additionally satisfy

        .. math::
            \boldsymbol{\phi}_{s}(\tau)-\boldsymbol{\phi}_{p}(\tau)
            =\boldsymbol{0},

        which realizes periodic nodal rotations with zero imposed macroscopic
        curvature. The history uses total analysis time, not step time.

        Nodes whose translational degrees of freedom are eliminated by an
        embedded-region constraint (e.g. fibers embedded in a matrix) are
        excluded from the translational equations, since Abaqus cannot form
        an equation on an eliminated DOF. Their translational periodicity
        is inherited from the periodic host. Any rotational DOFs are still
        coupled as above.

        Parameters
        ----------
        initialization_step : str
            The name of the step in which the boundary conditions are
            initialized.
        displacement_gradient_history : LoadHistory
            History of the macroscopic displacement gradient
            :math:`\bar{\boldsymbol{H}}(\tau)`.
        fixed_node : str, optional
            The name of a node set whose first admissible node is used
            as the anchor. If None, an anchor is selected automatically.
            The default is None.

        """

        if self._bc_initialized:
            self._clear_boundary_conditions()

        time_history = displacement_gradient_history.time_data
        displacement_gradients = displacement_gradient_history.load_data

        basis = self._macroscopic_gradient_basis()
        controls = self._initialize_periodic_controls(
            initialization_step, basis, fixed_node)

        self._apply_macroscopic_gradient_history(
            controls, time_history, displacement_gradients,
            initialization_step)

        self._bc_initialized = True
        self._macroscopic_controls = controls

    def apply_periodic_traction_bc(self, initialization_step, stress_history,
                                   fixed_node=None):
        r"""
        Apply periodic traction boundary conditions for stress control.

        The periodic equations contain shared macroscopic control DOFs. For a
        control :math:`q_{\alpha}` with tensor basis
        :math:`\boldsymbol{B}_{\alpha}`, its generalized force is

        .. math::
            Q_{\alpha}(\tau)
            =V\,\bar{\boldsymbol{T}}(\tau)
            :\boldsymbol{B}_{\alpha}.

        In a geometrically linear step, :math:`\boldsymbol{T}` is the
        effective Cauchy stress and the controls are engineering strains. In
        a geometrically nonlinear step, :math:`\boldsymbol{T}` is the
        effective first Piola--Kirchhoff stress. An upper-triangular
        deformation gradient fixes the macroscopic rigid rotation. The
        remaining stress components arise as reactions to this constraint.

        Parameters
        ----------
        initialization_step : str
            The name of the step in which the boundary conditions are
            initialized.
        stress_history : LoadHistory
            History of the effective Cauchy stress for geometrically linear
            steps or the effective first Piola--Kirchhoff stress for
            geometrically nonlinear steps.
        fixed_node : str, optional
            The name of a node set whose first admissible node is used as the
            anchor. If None, an anchor is selected automatically. The default
            is None.

        """

        if self._bc_initialized:
            self._clear_boundary_conditions()

        step = self.model.steps[initialization_step]
        finite_strain = step.nlgeom == ON
        time_history = stress_history.time_data
        stresses = stress_history.load_data

        basis = self._macroscopic_stress_control_basis(finite_strain)
        controls = self._initialize_periodic_controls(
            initialization_step, basis, fixed_node)
        volume = self.get_volume()
        generalized_forces = (
            volume*self._contract_tensor_history(stresses, basis))

        # Apply one generalized force history to every independent control.
        # A zero-valued history leaves its control DOF mechanically free.
        for index, control in enumerate(controls):
            values = generalized_forces[:, index]
            name = "MACROSCOPIC_STRESS_{}".format(index + 1)
            self._add_scalar_force_history(
                time_history, values, control["region"], initialization_step,
                name, control["dof"])

        self._bc_initialized = True
        self._macroscopic_controls = controls

    def _independent_periodic_sets(self, secondary, primary, embedded):
        """Return periodic node sets whose translations remain independent."""

        secondary_set = "NSET_" + secondary
        primary_set = "NSET_" + primary
        rve_sets = self.instance.sets
        if primary_set not in rve_sets or secondary_set not in rve_sets:
            return None
        if not embedded:
            return secondary_set, primary_set

        # Filter complete periodic pairs rather than individual nodes. A pair
        # embedded on only one side indicates an inconsistent cell coupling.
        secondary_nodes = self.part.sets[secondary_set].nodes
        primary_nodes = self.part.sets[primary_set].nodes
        if len(secondary_nodes) != len(primary_nodes):
            raise RuntimeError(
                "Nodes of periodic sets '{}' and '{}' do not form "
                "one-to-one pairs.".format(secondary_set, primary_set))

        secondary_labels, primary_labels = [], []
        for secondary_node, primary_node in zip(secondary_nodes,
                                                primary_nodes):
            secondary_embedded = secondary_node.label in embedded
            primary_embedded = primary_node.label in embedded
            if secondary_embedded != primary_embedded:
                raise RuntimeError(
                    "Periodic node pair ({}, {}) is embedded on only one "
                    "side of the RVE.".format(primary_node.label,
                                              secondary_node.label))
            if not secondary_embedded:
                secondary_labels.append(secondary_node.label)
                primary_labels.append(primary_node.label)

        if not secondary_labels:
            return None
        if len(secondary_labels) == len(secondary_nodes):
            return secondary_set, primary_set

        # Only a subset remains independent. Preserve its original ordering
        # in new sets so Abaqus couples corresponding labels by list index.
        secondary_set = "NSET_{}_INDEPENDENT".format(secondary)
        primary_set = "NSET_{}_INDEPENDENT".format(primary)
        if secondary_set not in self.part.sets:
            self.part.SetFromNodeLabels(
                name=secondary_set, nodeLabels=secondary_labels,
                unsorted=True)
        if primary_set not in self.part.sets:
            self.part.SetFromNodeLabels(
                name=primary_set, nodeLabels=primary_labels,
                unsorted=True)
        return secondary_set, primary_set

    def _periodic_boundary_rotations(self):
        """Couple nodal rotations periodically using unreduced connectivity."""

        if not (self._unreduced_element_types & ELEMENTS_ROTATIONAL_DOFS):
            return

        rotational_dofs = ([4, 5, 6] if self.model_dimension == THREE_D
                           else [6])

        node_element_types = self._unreduced_node_element_types

        # Use the unreduced structural trace so that a node orphaned by the
        # ownership reduction remains periodically tied to its partner. Pure
        # continuum pairs remain excluded and acquire no artificial rotations.
        for secondary, primary in PERIODIC_PAIRS.items():
            secondary_set = "NSET_" + secondary
            primary_set = "NSET_" + primary
            if (primary_set not in self.instance.sets
                    or secondary_set not in self.instance.sets):
                continue

            for dof in rotational_dofs:
                secondary_nodes = self.part.sets[secondary_set].nodes
                primary_nodes = self.part.sets[primary_set].nodes
                if len(secondary_nodes) != len(primary_nodes):
                    raise RuntimeError(
                        "Nodes of periodic sets '{}' and '{}' do not form "
                        "one-to-one pairs.".format(secondary_set,
                                                   primary_set))

                # Retain pairs for which both nodes possessed the respective
                # DOF before redundant periodic element copies were removed.
                paired_labels = []
                for secondary_node, primary_node in zip(secondary_nodes,
                                                        primary_nodes):
                    secondary_types = node_element_types.get(
                        secondary_node.label, set())
                    primary_types = node_element_types.get(
                        primary_node.label, set())
                    if ((secondary_types & ELEMENTS_ROTATIONAL_DOFS)
                            and (primary_types & ELEMENTS_ROTATIONAL_DOFS)):
                        paired_labels.append(
                            (secondary_node.label, primary_node.label))

                if not paired_labels:
                    continue
                secondary_labels, primary_labels = zip(*paired_labels)

                # Create one pair of ordered sets per rotational DOF. Abaqus
                # then expands a single equation over all paired set entries.
                secondary_subset = "{}_DOF_{}".format(secondary_set, dof)
                primary_subset = "{}_DOF_{}".format(primary_set, dof)
                if secondary_subset not in self.part.sets:
                    self.part.SetFromNodeLabels(
                        name=secondary_subset, nodeLabels=secondary_labels,
                        unsorted=True)
                if primary_subset not in self.part.sets:
                    self.part.SetFromNodeLabels(
                        name=primary_subset, nodeLabels=primary_labels,
                        unsorted=True)

                base_name = self.model_name + "."
                terms = [[1.0, base_name + secondary_subset, dof],
                         [-1.0, base_name + primary_subset, dof]]

                self.model.Equation(name="PBC_{}_{}_{}".format(
                    primary, secondary, dof), terms=terms)

    def select_rigid_body_anchor(self, fixed_node=None):
        """
        Select an independent node for suppressing rigid-body translation.

        The selected node is either an interior node or a node on a primary
        periodic boundary entity. Nodes belonging to an embedded region and
        nodes on secondary periodic entities are excluded.

        Parameters
        ----------
        fixed_node : str, optional
            Node-set name from which the anchor shall be selected. The
            ``NSET_`` prefix is optional. If omitted, a suitable node is
            selected automatically.

        Returns
        -------
        region : Region
            Abaqus region containing the selected node.
        node : MeshNode
            Selected Abaqus mesh node.

        """

        rve_sets = self.instance.sets
        embedded_labels = self._embedded_region_nodes()

        # Collect the labels of all periodic secondary nodes
        secondary_labels = set()
        for secondary in PERIODIC_PAIRS:
            set_name = "NSET_" + secondary
            if set_name in rve_sets:
                secondary_labels.update(
                    n.label for n in rve_sets[set_name].nodes)

        def first_valid_node(set_name):
            """Return the first independent node in the named set."""
            if set_name not in rve_sets:
                return None
            for node in rve_sets[set_name].nodes:
                if (node.label not in secondary_labels
                        and node.label not in embedded_labels):
                    return node
            return None

        # User-defined anchor
        if fixed_node is not None:
            set_name = (fixed_node if str(fixed_node).startswith("NSET_")
                        else "NSET_" + str(fixed_node))
            if set_name not in rve_sets:
                raise RuntimeError(
                    "The node set '{}' selected for rigid-body suppression "
                    "does not exist.".format(set_name))
            node = first_valid_node(set_name)
            if node is None:
                raise RuntimeError(
                    "The node set '{}' selected for rigid-body suppression "
                    "does not contain an independent node that is free to be "
                    "constrained. Choose a non-embedded interior node or a "
                    "primary boundary node."
                    .format(set_name))
            return Region(nodes=MeshNodeArray(nodes=[node])), node

        # Automatic anchor selection
        pure_primary_groups = ["POINT_1", "EDGE_1", "EDGE_4", "EDGE_9",
                               "FACE_1", "FACE_3", "FACE_5"]
        for group in pure_primary_groups:
            node = first_valid_node("NSET_" + group)
            if node is not None:
                return Region(nodes=MeshNodeArray(nodes=[node])), node

        # Fallback: any boundary or inner node that is not secondary
        for set_name in ("NSET_BOUNDARY_NODES", "NSET_INNER_NODES",
                         "NSET_ALL_NODES"):
            node = first_valid_node(set_name)
            if node is not None:
                return Region(nodes=MeshNodeArray(nodes=[node])), node

        raise RuntimeError(
            "Could not find a suitable node to suppress rigid-body motion. "
            "Please provide one explicitly through the optional 'fixed_node' "
            "argument.")

    def assign_solid_section(self, element_set_name, material_name):
        """
        Assign a solid material section to an element set.

        Parameters
        ----------
        element_set_name : str
            The name of the element set that is assigned the section.
        material_name : str
            The name of the material that is associated with the
            section. The material should exist already.

        """

        self.model.HomogeneousSolidSection(name=element_set_name,
                                           material=material_name)
        self._assign_general_section(element_set_name, element_set_name)

    def assign_shell_section(self, element_set_name, material_name, thickness,
                             num_integration_points=5, pre_integrate=False):
        """
        Assign a homogeneous shell section to an element set.

        By default, section integration is performed during the analysis so
        nonlinear constitutive behavior and history variables are retained.

        Parameters
        ----------
        element_set_name : str
            The name of the element set that is assigned the section.
        material_name : str
            The name of the material that is associated with the
            section. The material should exist already.
        thickness : float
            The thickness of the shell.
        num_integration_points : int, optional
            The number of integration points through the thickness. The
            default is 5.
        pre_integrate : bool, optional
            If True, pre-integrate the section stiffness before the analysis.
            Otherwise, integrate through the thickness during the analysis.

        """

        integration = ON if pre_integrate else OFF
        self.model.HomogeneousShellSection(name=element_set_name,
                                           material=material_name,
                                           thickness=thickness,
                                           preIntegrate=integration,
                                           numIntPts=num_integration_points)
        self._assign_general_section(element_set_name, element_set_name)

    def assign_beam_section(self, element_set_name, material_name, radius,
                            pre_integrate=False, poisson_ratio=0.0):
        """
        Assign a beam section with circular profile to an element set.

        Beam orientations are assigned automatically. By default, section
        integration is performed during the analysis so nonlinear
        constitutive behavior and history variables are retained.

        Parameters
        ----------
        element_set_name : str
            The name of the element set that is assigned the section.
        material_name : str
            The name of the material that is associated with the
            section. The material should exist already.
        radius : float
            The radius of the circular cross-sectional area.
        pre_integrate : bool, optional
            If True, pre-integrate the section stiffness before the analysis.
            Otherwise, integrate over the cross-section during the analysis.
        poisson_ratio : float, optional
            Effective section Poisson's ratio for cross-sectional area
            changes under axial stretch in geometrically nonlinear analysis.
            The default is 0.0.

        """

        integration = BEFORE_ANALYSIS if pre_integrate else DURING_ANALYSIS
        self.model.CircularProfile(name=element_set_name, r=radius)
        self.model.BeamSection(name=element_set_name,
                               integration=integration,
                               profile=element_set_name,
                               material=material_name,
                               poissonRatio=poisson_ratio)
        self._assign_general_section(element_set_name, element_set_name)
        self._assign_beam_section_orientation(element_set_name)
        self._section_radius[element_set_name] = radius

    def assign_truss_section(self, element_set_name, material_name, area):
        """
        Assign a truss section to an element set.

        Parameters
        ----------
        element_set_name : str
            The name of the element set that is assigned the section.
        material_name : str
            The name of the material that is associated with the
            section. The material should exist already.
        area : float
            The cross-sectional area of the truss.

        """

        self.model.TrussSection(name=element_set_name, material=material_name,
                                area=area)
        self._assign_general_section(element_set_name, element_set_name)
        self._section_radius[element_set_name] = (area/np.pi)**0.5

    def _assign_general_section(self, section_name, element_set_name):
        """Assign an existing material section to an element set."""

        # Accept both the public physical-group name and the prefixed set
        # name created during the Gmsh-to-Abaqus transfer.
        if element_set_name not in self.part.sets:
            element_set_name = "ELSET_{}".format(element_set_name)
        if element_set_name not in self.part.sets:
            raise RuntimeError("The element set was not found.")

        region = self.part.sets[element_set_name]
        self.part.SectionAssignment(region=region, sectionName=section_name)

    def _assign_beam_section_orientation(self, element_set_name):
        """Assign a cross-section direction orthogonal to each beam axis."""

        if element_set_name not in self.part.sets:
            element_set_name = "ELSET_{}".format(element_set_name)
        if element_set_name not in self.part.sets:
            raise RuntimeError("The element set was not found.")

        # For 2D beam models the first cross-section axis n1 must be the
        # out-of-plane direction
        if self.model_dimension == TWO_D_PLANAR:
            region = self.part.sets[element_set_name]
            self.part.assignBeamSectionOrientation(region=region,
                                                   method=N1_COSINES,
                                                   n1=(0.0, 0.0, -1.0))
            return

        # For 3D beam models the first cross-section axis n1 must be
        # perpendicular to the beam axis
        for element in self.part.sets[element_set_name].elements:
            # Compute unit tangent vector, i.e. the beam axis direction
            conn = element.connectivity
            node_start = self.part.nodes[conn[0]]
            node_end = self.part.nodes[conn[-1]]
            coords_start = np.array(node_start.coordinates)
            coords_end = np.array(node_end.coordinates)
            tangent = coords_end - coords_start
            tangent /= np.linalg.norm(tangent)

            # Pick a reference axis that is not parallel to the beam
            # axis and orthogonalize it against the tangent
            reference = np.array([1.0, 0.0, 0.0])
            if abs(np.dot(reference, tangent)) > 0.9:
                reference = np.array([0.0, 1.0, 0.0])
            normal = reference - np.dot(reference, tangent)*tangent
            normal /= np.linalg.norm(normal)

            assert abs(np.dot(tangent, normal)) < 1e-8

            # Assign orientation to the element
            region = Region(elements=MeshElementArray(elements=[element]))
            self.part.assignBeamSectionOrientation(region=region,
                                                   method=N1_COSINES,
                                                   n1=normal)

    def run_analysis(self, field_outputs=None, history_outputs=None,
                     **kwargs):
        """
        Create the job and run the finite element analysis in Abaqus.

        Parameters
        ----------
        field_outputs : str or iterable of str, optional
            The field outputs that shall be computed. The element nodal
            forces 'NFORC', nodal translations 'U', and nodal rotations
            'UR' needed by the homogenization post-processing are always
            requested in addition. The default is None.
        history_outputs : str or iterable of str, optional
            The history outputs that shall be computed. The default is None.
        **kwargs : object, optional
            Additional arguments that will be passed to the Abaqus job.
            See the documentation of the Abaqus Job class for details.

        """

        # Remove defaults
        if "F-Output-1" in self.model.fieldOutputRequests:
            del self.model.fieldOutputRequests["F-Output-1"]
        if "H-Output-1" in self.model.historyOutputRequests:
            del self.model.historyOutputRequests["H-Output-1"]

        # Do not modify containers supplied by the caller.
        field_outputs = _as_list(field_outputs)
        history_outputs = _as_list(history_outputs)

        # Request at least the outputs needed by average_stress and
        # average_power_increment.
        for output in ("NFORC", "U", "UR"):
            if output not in field_outputs:
                field_outputs.append(output)

        # Request the field outputs
        if len(field_outputs) > 0:
            for step in self.model.steps.keys():
                if step == "Initial":
                    continue
                name = "FIELD_OUTPUT_" + step
                if name in self.model.fieldOutputRequests:
                    del self.model.fieldOutputRequests[name]
                self.model.FieldOutputRequest(
                    name=name, createStepName=step, variables=field_outputs)

        # Request the history outputs
        if len(history_outputs) > 0:
            for step in self.model.steps.keys():
                if step == "Initial":
                    continue
                name = "HISTORY_OUTPUT_" + step
                if name in self.model.historyOutputRequests:
                    del self.model.historyOutputRequests[name]
                self.model.HistoryOutputRequest(
                    name=name, createStepName=step, variables=history_outputs)

        # Create and run the job. Repeated analyses use distinct names because
        # immediate reuse can leave solver resources associated with the old
        # job name.
        self.close_odb_file()
        self._job_count = getattr(self, "_job_count", 0) + 1
        job_name = "JOB_" + self.model_name
        if self._job_count > 1:
            job_name += "_{}".format(self._job_count)
        self._job_name = job_name
        if job_name in mdb.jobs.keys():
            del mdb.jobs[job_name]
        mdb.Job(name=job_name, model=self.model_name, **kwargs)
        mdb.jobs[job_name].submit()
        mdb.jobs[job_name].waitForCompletion()
        status = mdb.jobs[job_name].status
        # Abaqus may leave the job status unset even after a successful run.
        if status not in (None, COMPLETED):
            raise RuntimeError(
                "Abaqus job '{}' ended with status {}. See the job files "
                "for details.".format(job_name, status))

    def open_odb_file(self):
        """
        Open the output database file containing the simulation results.

        Post-processing methods reuse an output database opened through this
        method and leave it open when they return. If they open the database
        themselves, they also close it before returning.

        """

        odb_file = self.job_name + ".odb"
        if not os.path.isfile(odb_file):
            raise IOError(
                "The file {} does not exist".format(odb_file))

        # Reuse a database already registered in the Abaqus session. This is
        # important for repeated post-processing over many frames.
        if odb_file not in session.odbs.keys():
            session.openOdb(name=odb_file)
        self._odb = session.odbs[odb_file]

    def close_odb_file(self):
        """Close the output database file."""

        if self._odb is not None:
            self._odb.close()
        self._odb = None

    @staticmethod
    def _vtk_set_name(name, prefix):
        """Return an Abaqus set name with the required prefix."""

        return name if name.startswith(prefix) else prefix + name

    def _create_vtk_reader(self, field_outputs, node_sets, element_sets):
        """Create and configure the Paraqus output-database reader."""

        odb_file = self.job_name + ".odb"
        reader = OdbReader(odb_path=odb_file,
                           model_name=self.model_name,
                           instance_names=[self.model_name])

        # Paraqus accepts either a raw field or a field/invariant pair.
        for output in field_outputs:
            if isinstance(output, (tuple, list)) and len(output) == 2:
                reader.add_field_export_request(
                    output[0], invariant=output[1])
            else:
                reader.add_field_export_request(output)

        for name in element_sets:
            reader.add_set_export_request(
                self._vtk_set_name(name, "ELSET_"), set_type="ELEMENTS",
                instance_name=self.model_name)
        for name in node_sets:
            reader.add_set_export_request(
                self._vtk_set_name(name, "NSET_"), set_type="NODES",
                instance_name=self.model_name)
        return reader

    def _add_vtk_radius_field(self, instance_model, strut_radius):
        """Add the stored beam and truss radii to a Paraqus model."""

        if len(strut_radius) == 0:
            return

        # Expand set-wise section radii into an element-wise VTK scalar.
        element_radius = {}
        for name, value in strut_radius.items():
            set_name = self._vtk_set_name(name, "ELSET_")
            group = self.model_name + "." + set_name
            for tag in instance_model.elements.groups[group]:
                element_radius[tag] = value
        instance_model.add_field("RADIUS", list(element_radius.keys()),
                                 list(element_radius.values()),
                                 "ELEMENTS", "SCALAR")

    def _select_vtk_frames(self, reader, step_name=None, frame=None):
        """Return the requested ``(step_name, frame_index)`` pairs."""

        available_steps = list(self.odb.steps.keys())
        if step_name is None:
            step_names = [name for name in available_steps
                          if name != "Initial"]
        elif step_name not in available_steps:
            raise ValueError(
                "The output database does not contain step '{}'."
                .format(step_name))
        else:
            step_names = [step_name]

        # Paraqus reports only frames containing all requested fields. Check
        # the user selection against that filtered set rather than the raw ODB.
        selection = []
        for name in step_names:
            available_frames = reader.get_frame_indices(name)
            if frame is None:
                selection.extend((name, index)
                                 for index in available_frames)
                continue

            frame_index = frame
            if frame_index < 0:
                frame_index += reader.get_number_of_frames(name)
            if frame_index not in available_frames:
                raise ValueError(
                    "Frame {} of step '{}' is unavailable or does not "
                    "contain all requested fields."
                    .format(frame, name))
            selection.append((name, frame_index))

        return selection

    def _write_vtk_frames(self, path, clear, reader, strut_radius,
                          step_name=None, frame=None):
        """Write the requested output frames through Paraqus."""

        vtu_writer = BinaryWriter(path, clear_output_dir=clear)
        with CollectionWriter(vtu_writer, self.model_name) as writer:
            selection = self._select_vtk_frames(
                reader, step_name=step_name, frame=frame)
            for current_step, frame_index in selection:
                instances = reader.read_instances(
                    step_name=current_step, frame_index=frame_index)
                instance_model = list(instances)[0]
                self._add_vtk_radius_field(instance_model, strut_radius)
                writer.write(instance_model)

    def export_to_vtk(self, path, field_outputs=None, node_sets=None,
                      element_sets=None, radius=None, clear=False,
                      step_name=None, frame=None):
        """
        Export the simulation results to VTK file format.

        Paraqus is used to read the Abaqus output database and write the VTK
        files.

        Parameters
        ----------
        path : str or os.PathLike
            Path to the folder in which the files will be stored.
        field_outputs : str or iterable, optional
            Fields to export. Each iterable item may be a field name or a
            ``(field, invariant)`` tuple, e.g. ``[("S", "MISES")]``.
            The default is None.
        node_sets : str or iterable of str, optional
            The node sets that shall be exported. The default is None.
        element_sets : str or iterable of str, optional
            The element sets that shall be exported. The default is None.
        radius : mapping of str to float, optional
            A map from element set names to the strut radius. It overrides
            or supplements the radii recorded during section assignment.
            The default is None, i.e. only the recorded radii are used.
        clear : bool, optional
            If True, the output folder will be cleared if it already
            exists. The default is False.
        step_name : str, optional
            Name of the analysis step to export. If None, all non-initial
            steps are exported. The default is None.
        frame : int, optional
            Zero-based frame index to export. Negative indices count from
            the end of each step. If None, every frame containing all
            requested fields is exported. When ``step_name`` is None, the
            selected index is applied to every non-initial step. The default
            is None.

        """

        # Normalize the optional arguments (avoid mutable defaults)
        field_outputs = _as_list(field_outputs)
        node_sets = _as_list(node_sets)
        element_sets = _as_list(element_sets)

        # Strut radii for the radius cell field
        strut_radius = dict(self._section_radius)
        if radius is not None:
            strut_radius.update(radius)

        # The strut element sets must be exported for the radius field
        for set_name in strut_radius:
            if set_name not in element_sets:
                element_sets.append(set_name)

        if not os.path.isdir(path):
            os.makedirs(path)

        # A caller may keep an ODB open across repeated operations. Only close
        # databases whose lifetime starts inside this method.
        close_odb = self.odb is None
        self.open_odb_file()
        try:
            reader = self._create_vtk_reader(
                field_outputs, node_sets, element_sets)
            self._write_vtk_frames(
                path, clear, reader, strut_radius,
                step_name=step_name, frame=frame)
        finally:
            if close_odb:
                self.close_odb_file()

    def get_number_of_frames(self, step_name):
        """
        Return the number of frames for a given step.

        Parameters
        ----------
        step_name : str
            The name of the step.

        Returns
        -------
        n_frames : int
            The number of frames available in the given step.

        """

        close_odb = self.odb is None
        self.open_odb_file()
        try:
            return len(self.odb.steps[step_name].frames)
        finally:
            if close_odb:
                self.close_odb_file()

    def get_frame_time(self, step_name, frame=-1):
        """
        Return the total analysis time of an output frame.

        Abaqus stores a frame value relative to the beginning of its step.
        The total time is therefore the sum of the time accumulated before
        the step and the frame value within the step.

        Parameters
        ----------
        step_name : str
            Name of the analysis step.
        frame : int, optional
            Frame index. The default is -1.

        Returns
        -------
        float
            Total analysis time at the requested frame.

        """

        close_odb = self.odb is None
        self.open_odb_file()
        try:
            step = self.odb.steps[step_name]
            if step.domain != TIME:
                raise ValueError(
                    "Frame time is only defined for time-domain steps.")
            return float(step.totalTime + step.frames[frame].frameValue)
        finally:
            if close_odb:
                self.close_odb_file()

    def average_deformation_gradient(self, step_name, frame=-1):
        r"""
        Return the effective deformation gradient.

        The control DOFs represent the macroscopic displacement gradient
        :math:`\bar{\boldsymbol{H}}`. Under affine or periodic kinematics,
        the averaging theorem for the equivalent continuum representation
        gives

        .. math::
            \bar{\boldsymbol{F}}
            =\boldsymbol{I}+\bar{\boldsymbol{H}}
            =\frac{1}{V}\int_{\Omega_0}
            \boldsymbol{F}\,\mathrm{d}V.

        The method recovers this average from the shared macroscopic control
        DOFs. The definition applies to geometrically linear and nonlinear
        analyses. For small-strain stress control,
        :math:`\bar{\boldsymbol{H}}` is symmetric by construction. For
        finite-strain stress control, :math:`\bar{\boldsymbol{F}}` is upper
        triangular to fix the macroscopic rigid rotation.

        Parameters
        ----------
        step_name : str
            Name of the analysis step.
        frame : int, optional
            Frame index. The default is -1.

        Returns
        -------
        deformation_gradient : ndarray
            Macroscopic deformation gradient with shape ``(2, 2)`` or
            ``(3, 3)``.

        """

        close_odb = self.odb is None
        self.open_odb_file()
        try:
            if not self._macroscopic_controls:
                raise RuntimeError(
                    "Macroscopic controls are unavailable. Apply affine or "
                    "periodic boundary conditions before running the "
                    "analysis.")

            output_frame = self.odb.steps[step_name].frames[frame]
            if "U" not in output_frame.fieldOutputs.keys():
                raise RuntimeError("Field output 'U' is not available.")

            displacement = output_frame.fieldOutputs["U"]
            dim = 3 if self.model_dimension == THREE_D else 2
            gradient = np.zeros((dim, dim))
            for control in self._macroscopic_controls:
                instance = self.odb.rootAssembly.instances[
                    control["instance"]]
                region = instance.nodeSets["REFERENCE_POINT"]
                values = displacement.getSubset(region=region).values
                if len(values) != 1:
                    raise RuntimeError(
                        "A macroscopic control set does not contain exactly "
                        "one output value.")
                value = float(values[0].data[control["dof"] - 1])
                gradient += value*control["basis"]
            return np.eye(dim) + gradient
        finally:
            if close_odb:
                self.close_odb_file()

    def average_stress(self, step_name, frame=-1):
        r"""
        Compute the effective first Piola--Kirchhoff stress.

        With the force-on-node convention used by Abaqus ``NFORC``, the
        element nodal-force virial of the retained reduced model is

        .. math::
            \bar{\boldsymbol{P}}=-\frac{1}{V}
            \sum_{e\in\mathcal{S}_{h}^{\mathrm{red}}}
            \sum_{j\in e}\boldsymbol{f}^{(e)}_{j}
            \otimes\boldsymbol{X}_{j}.

        In the geometrically linear regime,
        :math:`\bar{\boldsymbol{P}}\approx\bar{\boldsymbol{\sigma}}`, so the
        same expression returns the effective Cauchy stress to first order.

        Parameters
        ----------
        step_name : str
            Name of the step.
        frame : int, optional
            The frame index. The default is -1.

        Returns
        -------
        stress : ndarray
            Effective first Piola--Kirchhoff stress
            :math:`\bar{\boldsymbol{P}}` in full tensor form, with shape
            ``(2, 2)`` or ``(3, 3)``.

        """

        close_odb = self.odb is None
        self.open_odb_file()
        try:
            dim = 3 if self.model_dimension == THREE_D else 2
            volume = self.get_volume()
            output_frame = self.odb.steps[step_name].frames[frame]

            # NFORC is stored as scalar components
            field_outputs = output_frame.fieldOutputs
            if "NFORC1" not in field_outputs.keys():
                raise RuntimeError("Field output 'NFORC' is not available.")

            odb_instance = self.odb.rootAssembly.instances[self.model_name]
            node_coords = {n.label: np.array(n.coordinates[0:dim])
                           for n in odb_instance.nodes}

            # Assemble internal nodal force vectors per (element, node).
            # Keeping duplicate node labels from different elements is
            # essential because the virial is an element-wise sum.
            forces = {}
            for i in range(dim):
                for f in field_outputs["NFORC{}".format(i + 1)].values:
                    if f.elementLabel is None:
                        continue
                    key = (f.elementLabel, f.nodeLabel)
                    if key not in forces:
                        forces[key] = np.zeros(dim)
                    forces[key][i] = f.data

            # Virial sum over the retained RVE elements
            stress = np.zeros((dim, dim), dtype=float)
            for (_, node_label), force in forces.items():
                stress += np.outer(force, node_coords[node_label])
            stress *= -1.0/volume
            return stress
        finally:
            if close_odb:
                self.close_odb_file()

    @staticmethod
    def _hat_operator(vector):
        """Return the skew tensor associated with an axial vector."""

        return np.array([[0.0, -vector[2], vector[1]],
                         [vector[2], 0.0, -vector[0]],
                         [-vector[1], vector[0], 0.0]])

    @staticmethod
    def _left_jacobian(rotation):
        """Evaluate the SO(3) left Jacobian, using its series near zero."""

        angle = np.linalg.norm(rotation)
        rotation_hat = AbaqusRVE._hat_operator(rotation)

        # The closed form loses precision through cancellation near zero.
        if angle < 1.0e-8:
            return (np.eye(3) + 0.5*rotation_hat
                    + rotation_hat.dot(rotation_hat)/6.0)
        return (np.eye(3)
                + (1.0 - np.cos(angle))/angle**2*rotation_hat
                + (angle - np.sin(angle))/angle**3
                * rotation_hat.dot(rotation_hat))

    @staticmethod
    def _odb_vector_field(outputs, name, instance):
        """Return an ODB nodal vector field keyed by node label."""

        if name not in outputs:
            return {}
        field = outputs[name].getSubset(region=instance)
        return {
            value.nodeLabel: np.atleast_1d(
                np.asarray(value.data, dtype=float))
            for value in field.values
        }

    def _odb_rotation_field(self, outputs, instance, dim):
        """Return ODB nodal rotations as three-component vectors."""

        # Abaqus may expose rotations as one vector field or as individual
        # scalar components, depending on the analysis and element family.
        if "UR" in outputs:
            rotations = self._odb_vector_field(outputs, "UR", instance)
            result = {}
            for node, value in rotations.items():
                if len(value) < 3:
                    raise RuntimeError(
                        "Rotational output 'UR' has fewer than three "
                        "components.")
                result[node] = np.asarray(value[:3], dtype=float)
            return result

        component_names = (("UR1", "UR2", "UR3") if dim == 3
                           else ("UR3",))
        result = {}
        for local_index, name in enumerate(component_names):
            if name not in outputs:
                continue
            field = outputs[name].getSubset(region=instance)
            component = local_index if dim == 3 else 2
            for value in field.values:
                result.setdefault(value.nodeLabel, np.zeros(3))
                result[value.nodeLabel][component] = float(value.data)
        return result

    @staticmethod
    def _consecutive_frames(step, frame):
        """Return the selected output frame and its predecessor."""

        # Normalize negative indexing before checking that a predecessor
        # exists. Frame zero cannot define a finite increment by itself.
        n_frames = len(step.frames)
        frame_index = frame if frame >= 0 else n_frames + frame
        if frame_index <= 0 or frame_index >= n_frames:
            raise IndexError(
                "The selected frame must have a preceding output frame.")
        return step.frames[frame_index], step.frames[frame_index - 1]

    @staticmethod
    def _translation_increments(current, previous, dim):
        """Return nodal translation increments between two frames."""

        increments = {}
        for node, value in current.items():
            if node not in previous:
                raise RuntimeError(
                    "Nodal translation output is inconsistent between "
                    "the consecutive frames.")
            increments[node] = value[:dim] - previous[node][:dim]
        return increments

    def _rotation_increments(self, current, previous):
        """Map rotation-vector increments to current spatial increments."""

        increments = {}
        for node, rotation in current.items():
            if node not in previous:
                raise RuntimeError(
                    "Nodal rotation output is inconsistent between the "
                    "consecutive frames.")

            # A finite difference of rotation vectors is not itself the
            # virtual spin. The left Jacobian maps it into the spatial
            # incremental rotation work-conjugate to the nodal moment.
            increment = rotation - previous[node]
            increments[node] = self._left_jacobian(rotation).dot(increment)
        return increments

    @staticmethod
    def _has_nodal_moments(outputs, instance, dim):
        """Return whether the current frame contains nodal moments."""

        names = (["NFORC4", "NFORC5", "NFORC6"] if dim == 3
                 else ["NFORC6"])
        return any(name in outputs
                   and len(outputs[name].getSubset(
                       region=instance).values) > 0
                   for name in names)

    @staticmethod
    def _translation_incremental_work(outputs, instance, increments, dim):
        """Assemble the translational contribution to incremental work."""

        # NFORC follows the force-on-node convention. Its negative therefore
        # gives the internal element force used in the work expression.
        work = 0.0
        for component in range(dim):
            name = "NFORC{}".format(component + 1)
            if name not in outputs:
                raise RuntimeError(
                    "Field output '{}' is required.".format(name))
            field = outputs[name].getSubset(region=instance)
            for value in field.values:
                if value.elementLabel is None:
                    continue
                increment = increments.get(value.nodeLabel)
                if increment is not None:
                    work -= float(value.data)*increment[component]
        return work

    @staticmethod
    def _rotation_incremental_work(outputs, instance, increments, dim):
        """Assemble the moment--rotation contribution to incremental work."""

        # Components 4--6 are nodal moments in 3D. Only component 6 and the
        # corresponding out-of-plane rotation exist in a planar model.
        work = 0.0
        components = ((3, 4, 5) if dim == 3 else (5,))
        for component in components:
            name = "NFORC{}".format(component + 1)
            if name not in outputs:
                continue
            field = outputs[name].getSubset(region=instance)
            rotation_component = component - 3 if dim == 3 else 2
            for value in field.values:
                if value.elementLabel is None:
                    continue
                rotation = increments.get(value.nodeLabel)
                if rotation is not None:
                    work -= float(value.data)*rotation[rotation_component]
        return work

    def average_power_increment(self, step_name, frame=-1):
        r"""
        Compute the microscopic incremental-work density.

        The finite increments between the selected frame and the immediately
        preceding frame are inserted as a test direction in the discrete
        Hill--Mandel relation. With current-state element forces and moments,

        .. math::
            \Delta w_\mathrm{micro} = -\frac{1}{V}
            \sum_{e\in\mathcal{S}_{h}^{\mathrm{red}}}\sum_{j\in e}
            \left(\boldsymbol{f}^{(e)}_j\cdot\Delta\boldsymbol{u}_j
            +\boldsymbol{m}^{(e)}_j\cdot
            \boldsymbol{\eta}^{\Delta}_j\right),

        where :math:`\boldsymbol{\eta}^{\Delta}_j =
        \boldsymbol{J}_\mathrm{l}(\boldsymbol{\phi}_j)
        \Delta\boldsymbol{\phi}_j`. In two-dimensional models, only the
        out-of-plane rotational component is considered. Nodes without
        rotational degrees of freedom contribute only through their
        translations.

        The analysis must contain the field outputs ``NFORC``, ``U`` and,
        when rotational degrees of freedom are present, ``UR``. These are
        requested by default by :meth:`run_analysis`.

        Consecutive rotation-vector outputs must remain on a common,
        continuous parameterization branch. A branch jump makes their direct
        difference unsuitable for the incremental rotational work.

        Parameters
        ----------
        step_name : str
            Name of the analysis step.
        frame : int, optional
            Current frame index. The immediately preceding frame supplies
            the finite increment. The default is -1.

        Returns
        -------
        float
            Microscopic incremental-work density
            :math:`\Delta w_\mathrm{micro}`.

        """

        close_odb = self.odb is None
        self.open_odb_file()
        try:
            # The selected frame supplies the current element resultants. Its
            # predecessor defines the finite kinematic increment.
            step = self.odb.steps[step_name]
            current, previous = self._consecutive_frames(step, frame)
            current_outputs = current.fieldOutputs
            previous_outputs = previous.fieldOutputs
            if "U" not in current_outputs or "U" not in previous_outputs:
                raise RuntimeError(
                    "Field output 'U' is required in both consecutive "
                    "frames.")
            if "NFORC1" not in current_outputs:
                raise RuntimeError(
                    "Field output 'NFORC' is required in the current frame.")

            dim = 3 if self.model_dimension == THREE_D else 2
            odb_instance = self.odb.rootAssembly.instances[self.model_name]

            # Read translations and rotations into label-keyed dictionaries
            # so different ODB field layouts can be treated uniformly.
            translations_current = self._odb_vector_field(
                current_outputs, "U", odb_instance)
            translations_previous = self._odb_vector_field(
                previous_outputs, "U", odb_instance)
            rotations_current = self._odb_rotation_field(
                current_outputs, odb_instance, dim)
            rotations_previous = self._odb_rotation_field(
                previous_outputs, odb_instance, dim)

            if (self._has_nodal_moments(current_outputs, odb_instance, dim)
                    and (not rotations_current or not rotations_previous)):
                raise RuntimeError(
                    "Field output 'UR' is required in both consecutive "
                    "frames when nodal moments are present.")

            translation_increment = self._translation_increments(
                translations_current, translations_previous, dim)
            rotation_increment = self._rotation_increments(
                rotations_current, rotations_previous)

            # Contract the current internal element resultants with the
            # finite increments and normalize by the reference-cell measure.
            incremental_work = self._translation_incremental_work(
                current_outputs, odb_instance, translation_increment, dim)
            incremental_work += self._rotation_incremental_work(
                current_outputs, odb_instance, rotation_increment, dim)

            return incremental_work/self.get_volume()
        finally:
            if close_odb:
                self.close_odb_file()


class LoadHistory(object):
    r"""
    Tensor-valued macroscopic loading history.

    The consuming boundary-condition method determines whether the returned
    tensor represents a macroscopic displacement gradient, strain, or stress.
    Values are sampled at total analysis times representing the pseudo-time
    :math:`\tau`.

    Parameters
    ----------
    time : one-dimensional ArrayLike
        Finite, strictly increasing total analysis-time values at which the
        history is prescribed. At least one value is required.
    history : callable
        Function mapping time to a tensor represented by a ``(3, 3)`` array.

    Attributes
    ----------
    time_data : ndarray
        Stored total analysis-time values.
    load_data : ndarray
        Tensor values evaluated at the stored times.

    """

    def __init__(self, time, history):
        self._time = np.asarray(time, dtype=float)
        if self._time.ndim != 1:
            raise ValueError("The time data must be one-dimensional.")
        if self._time.size == 0:
            raise ValueError("The time data must contain at least one value.")
        if not np.all(np.isfinite(self._time)):
            raise ValueError("The time data must contain only finite values.")
        if np.any(np.diff(self._time) <= 0.0):
            raise ValueError("The time data must be strictly increasing.")
        if not callable(history):
            raise TypeError("The history must be callable.")
        self._history = history

        # Evaluate one sample immediately so malformed history functions fail
        # when the LoadHistory is constructed rather than during model setup.
        _ = self[0]

    @property
    def time_data(self):
        """
        Total analysis-time values of the load history.

        Returns
        -------
        ndarray
            The time data points.

        """
        return self._time

    @property
    def load_data(self):
        """
        Tensor values evaluated at all stored time values.

        Returns
        -------
        data : ndarray
            The load data points.

        """
        return np.array([value for _, value in self])

    def __iter__(self):
        for index in range(len(self.time_data)):
            yield self[index]

    def __getitem__(self, i):
        time = float(self.time_data[i])
        load = np.array(self(time))

        if load.shape != (3, 3):
            raise ValueError(
                "The history function must return the load in full 3D tensor "
                "notation as a (3, 3) array.")

        return time, load

    def __call__(self, time):
        """
        Evaluate the prescribed loading history.

        Parameters
        ----------
        time : float
            Total analysis time at which the history is evaluated.

        Returns
        -------
        load : ArrayLike
            Macroscopic tensor returned by the history function.

        """
        return self._history(time)

    def __str__(self):
        return "LoadHistory with {} data points".format(len(self.time_data))

    def __repr__(self):
        return self.__str__()

    def as_table(self):
        """
        Get all pairs of time and load at once as a table.

        Returns
        -------
        data : tuple of 2-tuples
            The ``(time, load)`` pairs, in which each time is a float and
            each load is an ndarray.

        """

        return tuple((time, np.array(value)) for time, value in self)
