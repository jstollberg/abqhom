# SPDX-FileCopyrightText: 2023-2026 Jonathan Stollberg
# SPDX-License-Identifier: GPL-3.0-or-later

"""
Granular tests for AbaqusRVE that exercise individual pieces of the API
without running a finite element analysis: construction, set transfer,
the removal of redundant periodic elements, the rigid-body anchor
selection and the recorded section radii. These need the Abaqus kernel.

"""
import shutil
import tempfile
import unittest

import numpy as np

from abaqusConstants import (THREE_D, TWO_D_PLANAR, ON, OFF, DURING_ANALYSIS,
                             BEFORE_ANALYSIS, TIME, FREQUENCY)

import abqhom.abqmodel as abqmodel
from abqhom.abqmodel import AbaqusRVE, LoadHistory
from abqhom.constants import PERIODIC_PAIRS
from abqhom.gmshmodel import GmshRVE
from abqhom.tests import fixtures
from abqhom.tests.base import AbaqusTestCase
from abqhom.utils import voigt_to_tensor


def _uniaxial_history():
    """A trivial uniaxial (symmetric) strain history for BC tests."""
    def strain_history(time):
        """Return the ramped uniaxial macroscopic strain."""
        strain = np.zeros(6)
        strain[0] = 1.0e-3
        return time*voigt_to_tensor(strain, "STRAIN")
    return LoadHistory(np.array([0.0, 1.0]), strain_history)


def _build(builder, element_size=1.0, custom_types=None):
    """Build, mesh, and transfer a fixture to an AbaqusRVE."""
    name = builder()
    rve = GmshRVE(name)
    rve.add_periodic_mesh_constraints()
    rve.generate_mesh(element_size=element_size)
    return AbaqusRVE(rve, custom_types=custom_types)


class TestLoadHistory(unittest.TestCase):
    """Test validation and iteration of prescribed load histories."""

    @staticmethod
    def _history(time):
        """Return a simple tensor-valued history for validation tests."""
        return np.eye(3)*time

    def test_rejects_empty_time_data(self):
        """A load history requires at least one time value."""
        self.assertRaises(ValueError, LoadHistory, [], self._history)

    def test_rejects_multidimensional_time_data(self):
        """Time data must be a one-dimensional sequence."""
        self.assertRaises(ValueError, LoadHistory, [[0.0, 1.0]],
                          self._history)

    def test_rejects_nonfinite_time_data(self):
        """Time data may not contain nonfinite values."""
        self.assertRaises(ValueError, LoadHistory, [0.0, np.inf],
                          self._history)

    def test_rejects_nonincreasing_time_data(self):
        """Time values must be strictly increasing."""
        self.assertRaises(ValueError, LoadHistory, [0.0, 0.0], self._history)
        self.assertRaises(ValueError, LoadHistory, [1.0, 0.0], self._history)

    def test_rejects_noncallable_history(self):
        """The prescribed history must be callable."""
        self.assertRaises(TypeError, LoadHistory, [0.0, 1.0], None)

    def test_rejects_history_with_invalid_tensor_shape(self):
        """The history function must return a full second-order tensor."""
        self.assertRaises(ValueError, LoadHistory, [0.0, 1.0],
                          lambda time: np.zeros(6))

    def test_iteration_properties_and_table_are_consistent(self):
        """All public views expose the same evaluated load history."""
        times = np.array([0.0, 0.5, 1.0])
        history = LoadHistory(times, self._history)

        np.testing.assert_array_equal(history.time_data, times)
        expected = np.array([self._history(time) for time in times])
        np.testing.assert_allclose(history.load_data, expected)

        table = history.as_table()
        self.assertEqual(len(table), len(times))
        for index, (time, load) in enumerate(table):
            self.assertEqual(time, times[index])
            np.testing.assert_allclose(load, expected[index])

    def test_iteration_is_reentrant(self):
        """Nested iteration does not alter another active iterator."""
        times = np.array([0.0, 0.5, 1.0])
        history = LoadHistory(times, self._history)
        outer = iter(history)

        first_time, _ = next(outer)
        self.assertEqual(first_time, times[0])
        self.assertEqual(len(list(history)), len(times))
        second_time, _ = next(outer)
        self.assertEqual(second_time, times[1])


class TestRotationalKinematics(unittest.TestCase):
    """Test rotation-vector mappings used for incremental work."""

    def test_left_jacobian_is_identity_at_zero_rotation(self):
        """The SO(3) left Jacobian approaches the identity at zero."""
        jacobian = AbaqusRVE._left_jacobian(np.zeros(3))
        np.testing.assert_allclose(jacobian, np.eye(3))

    def test_left_jacobian_matches_finite_axis_rotation(self):
        """The closed form is correct for a finite rotation about z."""
        angle = 0.5*np.pi
        jacobian = AbaqusRVE._left_jacobian(
            np.array([0.0, 0.0, angle]))
        factor = 2.0/np.pi
        expected = np.array([[factor, -factor, 0.0],
                             [factor, factor, 0.0],
                             [0.0, 0.0, 1.0]])
        np.testing.assert_allclose(jacobian, expected)


class TestAnalysisExecution(AbaqusTestCase):
    """Test Abaqus job submission and completion handling."""

    @staticmethod
    def _run_with_status(status):
        """Run an analysis with a mocked Abaqus job status."""
        class Model(object):
            """Provide the model containers accessed by run_analysis."""

            def __init__(self):
                """Initialize empty output requests and an initial step."""
                self.fieldOutputRequests = {}
                self.historyOutputRequests = {}
                self.steps = {"Initial": object()}

        class Job(object):
            """Represent a submitted job with a prescribed status."""

            def __init__(self):
                """Store the requested completion status."""
                self.status = status

            @staticmethod
            def submit():
                """Accept the mocked job submission."""

            @staticmethod
            def waitForCompletion():
                """Return without changing the prescribed status."""

        class ModelDatabase(object):
            """Create and retain mocked Abaqus jobs."""

            def __init__(self):
                """Initialize the mocked job repository."""
                self.jobs = {}

            def Job(self, name, **kwargs):
                """Create a job with the prescribed completion status."""
                self.jobs[name] = Job()

        unit = object.__new__(AbaqusRVE)
        unit._model_name = "MOCKED_STATUS"
        unit._model = Model()
        unit._odb = None
        unit._job_name = None
        unit._job_count = 0

        original_mdb = abqmodel.mdb
        abqmodel.mdb = ModelDatabase()
        try:
            unit.run_analysis()
        finally:
            abqmodel.mdb = original_mdb

    def test_run_analysis_accepts_legacy_missing_job_status(self):
        """A missing job status is accepted for legacy Abaqus releases."""
        self._run_with_status(None)

    def test_run_analysis_rejects_unsuccessful_job_status(self):
        """A definite unsuccessful job status raises a runtime error."""
        self.assertRaises(RuntimeError, self._run_with_status, "ABORTED")


class TestVTKExport(AbaqusTestCase):
    """Test VTK reader configuration and frame selection."""

    def test_vtk_reader_uses_current_job_name(self):
        """VTK export reads the most recently submitted repeated job."""
        class Reader(object):
            """Record the ODB path supplied by AbaqusRVE."""

            def __init__(self, odb_path, **kwargs):
                """Store the requested ODB path."""
                self.odb_path = odb_path

        original_reader = getattr(abqmodel, "OdbReader", None)
        abqmodel.OdbReader = Reader
        try:
            unit = object.__new__(AbaqusRVE)
            unit._model_name = "REPEATED"
            unit._job_name = "JOB_REPEATED_6"
            reader = unit._create_vtk_reader([], [], [])
            self.assertEqual(reader.odb_path, "JOB_REPEATED_6.odb")
        finally:
            if original_reader is None:
                delattr(abqmodel, "OdbReader")
            else:
                abqmodel.OdbReader = original_reader

    @staticmethod
    def _vtk_selection_fixture():
        """Return a minimal RVE and reader for VTK frame-selection tests."""
        class Steps(dict):
            """Mimic an Abaqus step repository with stable key order."""

            def keys(self):
                """Return the available step names."""
                return ["Initial", "LOAD_1", "LOAD_2"]

        class Odb(object):
            """Provide the steps used for VTK selection."""

            steps = Steps((name, object()) for name in
                          ("Initial", "LOAD_1", "LOAD_2"))

        class Reader(object):
            """Provide the available frames for each output step."""

            frames = {"LOAD_1": [0, 1, 2], "LOAD_2": [0, 2, 3]}
            frame_counts = {"LOAD_1": 3, "LOAD_2": 4}

            def get_frame_indices(self, step_name):
                """Return frames containing all requested output fields."""
                return self.frames[step_name]

            def get_number_of_frames(self, step_name):
                """Return the complete frame count for a step."""
                return self.frame_counts[step_name]

        unit = object.__new__(AbaqusRVE)
        unit._odb = Odb()
        return unit, Reader()

    def test_vtk_selection_defaults_to_all_noninitial_frames(self):
        """The default VTK selection retains all eligible output frames."""
        unit, reader = self._vtk_selection_fixture()
        selection = unit._select_vtk_frames(reader)
        self.assertEqual(
            selection,
            [("LOAD_1", 0), ("LOAD_1", 1), ("LOAD_1", 2),
             ("LOAD_2", 0), ("LOAD_2", 2), ("LOAD_2", 3)])

    def test_vtk_selection_limits_step_and_frame(self):
        """A step and frame select one VTK output state."""
        unit, reader = self._vtk_selection_fixture()
        selection = unit._select_vtk_frames(
            reader, step_name="LOAD_2", frame=2)
        self.assertEqual(selection, [("LOAD_2", 2)])

    def test_vtk_selection_supports_negative_frame_indices(self):
        """A negative VTK frame index is resolved within every step."""
        unit, reader = self._vtk_selection_fixture()
        selection = unit._select_vtk_frames(reader, frame=-1)
        self.assertEqual(selection, [("LOAD_1", 2), ("LOAD_2", 3)])

    def test_vtk_selection_rejects_unavailable_state(self):
        """VTK selection rejects unknown steps and unavailable frames."""
        unit, reader = self._vtk_selection_fixture()
        self.assertRaises(
            ValueError, unit._select_vtk_frames, reader, "UNKNOWN", None)
        self.assertRaises(
            ValueError, unit._select_vtk_frames, reader, "LOAD_2", 1)

    def test_vtk_export_accepts_scalar_string_arguments(self):
        """Scalar output and set names are treated as single items."""
        captured = {}
        unit = object.__new__(AbaqusRVE)
        unit._section_radius = {}
        unit._odb = object()
        unit.open_odb_file = lambda: None

        def create_reader(field_outputs, node_sets, element_sets):
            """Record the normalized export arguments."""
            captured["field_outputs"] = field_outputs
            captured["node_sets"] = node_sets
            captured["element_sets"] = element_sets
            return object()

        unit._create_vtk_reader = create_reader
        unit._write_vtk_frames = lambda *args, **kwargs: None
        directory = tempfile.mkdtemp(prefix="abqhom_vtk_")
        try:
            unit.export_to_vtk(
                directory, field_outputs="PEEQ",
                node_sets="BOUNDARY_NODES", element_sets="CONTINUUM")
        finally:
            shutil.rmtree(directory, ignore_errors=True)

        self.assertEqual(captured["field_outputs"], ["PEEQ"])
        self.assertEqual(captured["node_sets"], ["BOUNDARY_NODES"])
        self.assertEqual(captured["element_sets"], ["CONTINUUM"])


class TestConstruction(AbaqusTestCase):
    """Test transfer of Gmsh geometry into an Abaqus model."""

    def test_model_dimension_3d(self):
        """A spatial Gmsh cell becomes a three-dimensional Abaqus RVE."""
        unit = _build(lambda: fixtures.simple_cubic("A", 2.0))
        self.assertEqual(unit.model_dimension, THREE_D)
        self.assertIsNotNone(unit.part)
        self.assertIsNotNone(unit.instance)

    def test_model_dimension_2d(self):
        """A planar Gmsh cell becomes a planar Abaqus RVE."""
        unit = _build(lambda: fixtures.square_lattice("B", 2.0))
        self.assertEqual(unit.model_dimension, TWO_D_PLANAR)

    def test_bounding_box_matches_geometry(self):
        """The transferred Abaqus RVE retains the Gmsh bounding box."""
        unit = _build(lambda: fixtures.simple_cubic("C", 2.0))
        np.testing.assert_allclose(
            unit.get_bounding_box(), [-1, -1, -1, 1, 1, 1])

    def test_volume_matches_3d_geometry(self):
        """RVE volume equals the cuboidal cell volume in three dimensions."""
        unit = _build(lambda: fixtures.simple_cubic("C3", 2.0))
        self.assertAlmostEqual(unit.get_volume(), 8.0)

    def test_volume_is_area_for_2d_geometry(self):
        """RVE volume denotes the cell area for a planar model."""
        unit = _build(lambda: fixtures.square_lattice("C2", 2.0))
        self.assertAlmostEqual(unit.get_volume(), 4.0)


class TestODBPostprocessing(AbaqusTestCase):
    """Test output-database lifetime and frame metadata."""

    def test_missing_odb_raises_io_error(self):
        """Opening a nonexistent output database raises an I/O error."""
        unit = object.__new__(AbaqusRVE)
        unit._model_name = "ODB_THAT_DOES_NOT_EXIST"
        unit._odb = None
        self.assertRaises(IOError, unit.open_odb_file)

    def test_frame_time_includes_time_accumulated_before_step(self):
        """Frame time includes the total time accumulated before its step."""
        class Frame(object):
            """Provide a relative frame time."""

            def __init__(self, value):
                """Store the relative frame time."""
                self.frameValue = value

        class Step(object):
            """Provide the time metadata and frames of one step."""

            domain = TIME
            totalTime = 2.0
            frames = [Frame(0.0), Frame(0.75)]

        class Odb(object):
            """Provide a minimal step repository."""

            steps = {"LOAD": Step()}

        unit = object.__new__(AbaqusRVE)
        unit._odb = None
        unit.open_odb_file = lambda: setattr(unit, "_odb", Odb())
        unit.close_odb_file = lambda: setattr(unit, "_odb", None)

        self.assertAlmostEqual(unit.get_frame_time("LOAD", -1), 2.75)
        self.assertIsNone(unit.odb)

    def test_frame_time_rejects_non_time_domain_step(self):
        """Frequency-domain frames do not define a total analysis time."""
        class Step(object):
            """Provide a non-time-domain analysis step."""

            domain = FREQUENCY

        class Odb(object):
            """Provide a minimal frequency-step repository."""

            steps = {"FREQUENCY": Step()}

        unit = object.__new__(AbaqusRVE)
        unit._odb = None
        unit.open_odb_file = lambda: setattr(unit, "_odb", Odb())
        unit.close_odb_file = lambda: setattr(unit, "_odb", None)

        self.assertRaises(ValueError, unit.get_frame_time, "FREQUENCY")
        self.assertIsNone(unit.odb)

    def test_number_of_frames_closes_odb(self):
        """A method-owned ODB is closed after reading the frame count."""
        class Step(object):
            """Provide two output frames."""

            frames = [object(), object()]

        class Odb(object):
            """Provide a minimal step repository."""

            steps = {"LOAD": Step()}

        unit = object.__new__(AbaqusRVE)
        unit._odb = None
        unit.open_odb_file = lambda: setattr(unit, "_odb", Odb())
        unit.close_odb_file = lambda: setattr(unit, "_odb", None)

        self.assertEqual(unit.get_number_of_frames("LOAD"), 2)
        self.assertIsNone(unit.odb)

    def test_preopened_odb_remains_open_during_postprocessing(self):
        """Post-processing does not close an ODB opened by the caller."""
        class Frame(object):
            """Provide time and empty field-output data."""

            def __init__(self, value):
                """Store the relative time and empty field outputs."""
                self.frameValue = value
                self.fieldOutputs = {}

        class Step(object):
            """Provide a minimal time-domain analysis step."""

            domain = TIME
            totalTime = 2.0
            frames = [Frame(0.0), Frame(0.75)]

        class Odb(object):
            """Provide the minimal step repository used by post-processing."""

            steps = {"LOAD": Step()}

        odb = Odb()
        unit = object.__new__(AbaqusRVE)
        unit._model_dimension = THREE_D
        unit._bounding_box = (0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
        unit._odb = odb
        unit.open_odb_file = lambda: None
        close_calls = []
        unit.close_odb_file = lambda: close_calls.append(True)

        self.assertEqual(unit.get_number_of_frames("LOAD"), 2)
        self.assertAlmostEqual(unit.get_frame_time("LOAD"), 2.75)
        self.assertRaises(RuntimeError, unit.average_stress, "LOAD")
        self.assertRaises(
            RuntimeError, unit.average_power_increment, "LOAD")
        self.assertIs(unit.odb, odb)
        self.assertEqual(close_calls, [])

    def test_average_stress_closes_odb_after_error(self):
        """A method-owned ODB is also closed along exceptional paths."""
        class Frame(object):
            """Provide a frame without required force output."""

            fieldOutputs = {}

        class Step(object):
            """Provide the incomplete output frame."""

            frames = [Frame()]

        class Odb(object):
            """Provide a minimal step repository."""

            steps = {"LOAD": Step()}

        unit = object.__new__(AbaqusRVE)
        unit._model_dimension = THREE_D
        unit._bounding_box = (0.0, 0.0, 0.0, 1.0, 1.0, 1.0)
        unit._odb = None
        unit.open_odb_file = lambda: setattr(unit, "_odb", Odb())
        unit.close_odb_file = lambda: setattr(unit, "_odb", None)

        self.assertRaises(RuntimeError, unit.average_stress, "LOAD")
        self.assertIsNone(unit.odb)


class TestReduction(AbaqusTestCase):
    """Test set transfer and periodic boundary-element reduction."""

    def test_node_and_element_sets_are_transferred(self):
        """Physical and generated sets are transferred into Abaqus."""
        unit = _build(lambda: fixtures.simple_cubic("D", 2.0))
        self.assertIn("ELSET_STRUTS", unit.part.sets)
        self.assertIn("NSET_ALL_NODES", unit.part.sets)
        self.assertIn("NSET_POINT_1", unit.part.sets)

    def test_secondary_elements_are_removed_but_nodes_are_retained(self):
        """Reduction removes secondary elements without deleting nodes."""
        fixtures.simple_cubic("D2", length=2.0)
        rve = GmshRVE("D2")
        rve.add_periodic_mesh_constraints()
        rve.generate_mesh(element_size=1.0)
        rve.build_element_sets()
        all_nodes, _ = rve.get_nodes()
        remaining_elements = (len(rve.element_sets["ALL_ELEMENTS"])
                              - len(rve.element_sets["SECONDARY_ELEMENTS"]))

        unit = AbaqusRVE(rve)

        self.assertEqual(len(unit.part.nodes), len(all_nodes))
        self.assertEqual(len(unit.part.elements), remaining_elements)
        self.assertEqual(len(unit.part.sets["ELSET_STRUTS"].elements),
                         remaining_elements)

    def test_reduction_does_not_require_a_matching_boundary_mesh(self):
        """Geometric ownership reduction is independent of node matching."""
        fixtures.simple_cubic("D2_NONMATCHING", length=2.0)
        rve = GmshRVE("D2_NONMATCHING")
        rve.generate_mesh(element_size=0.7)
        rve.build_element_sets()
        remaining_elements = (len(rve.element_sets["ALL_ELEMENTS"])
                              - len(rve.element_sets["SECONDARY_ELEMENTS"]))

        self.assertFalse(rve.periodic_mesh)
        unit = AbaqusRVE(rve)

        self.assertEqual(len(unit.part.elements), remaining_elements)

    def test_secondary_elements_can_be_retained(self):
        """The unreduced periodic representation remains available."""
        fixtures.simple_cubic("D3", length=2.0)
        rve = GmshRVE("D3")
        rve.add_periodic_mesh_constraints()
        rve.generate_mesh(element_size=1.0)
        rve.build_element_sets()

        unit = AbaqusRVE(rve, remove_secondary=False)

        self.assertEqual(len(unit.part.elements),
                         len(rve.element_sets["ALL_ELEMENTS"]))
        self.assertEqual(
            len(unit.part.sets["ELSET_SECONDARY_ELEMENTS"].elements),
            len(rve.element_sets["SECONDARY_ELEMENTS"]))

    def test_orphaned_structural_nodes_keep_periodic_rotations(self):
        """Removed elements do not erase their nodes' rotational traces."""
        fixtures.simple_cubic("D4", length=2.0)
        rve = GmshRVE("D4")
        rve.add_periodic_mesh_constraints()
        rve.generate_mesh(element_size=1.0)
        unit = AbaqusRVE(rve)

        retained = set()
        for element in unit.part.elements:
            for index in element.connectivity:
                retained.add(unit.part.nodes[index].label)
        orphaned = {node.label for node in unit.part.nodes} - retained

        self.assertTrue(orphaned)
        self.assertTrue(orphaned.issubset(
            set(unit._unreduced_node_element_types)))

        unit._periodic_boundary_rotations()
        constrained = set()
        for name in unit.part.sets.keys():
            if name.endswith("_DOF_4"):
                constrained.update(node.label
                                   for node in unit.part.sets[name].nodes)
        self.assertTrue(orphaned.issubset(constrained))


class TestRigidBodyAnchor(AbaqusTestCase):
    """Test automatic and user-defined rigid-body anchors."""

    def test_anchor_is_a_corner_for_a_cubic_cell(self):
        """Automatic rigid-body anchoring selects a primary corner."""
        unit = _build(lambda: fixtures.simple_cubic("K", 2.0))
        _, node = unit.select_rigid_body_anchor()
        corner_labels = [n.label for n
                         in unit.instance.sets["NSET_POINT_1"].nodes]
        self.assertIn(node.label, corner_labels)

    def test_anchor_is_not_a_periodic_secondary_node(self):
        """Automatic anchoring excludes periodic secondary nodes."""
        unit = _build(lambda: fixtures.plus_lattice_2d("L", 2.0))
        _, node = unit.select_rigid_body_anchor()
        secondary_labels = set()
        for secondary in PERIODIC_PAIRS:
            set_name = "NSET_" + secondary
            if set_name in unit.instance.sets:
                for n in unit.instance.sets[set_name].nodes:
                    secondary_labels.add(n.label)
        self.assertNotIn(node.label, secondary_labels)

    def test_user_defined_anchor_is_used(self):
        """A user-specified node set controls rigid-body anchoring."""

        # The BCC cell has an interior center node, so INNER_NODES is not
        # empty and can be used as a user-defined anchor.
        unit = _build(lambda: fixtures.bcc("M", 2.0))
        _, node = unit.select_rigid_body_anchor(fixed_node="INNER_NODES")
        inner_labels = [n.label for n
                        in unit.instance.sets["NSET_INNER_NODES"].nodes]
        self.assertIn(node.label, inner_labels)

    def test_anchor_is_not_an_embedded_node(self):
        """Automatic anchoring excludes translation-eliminated nodes."""
        unit = _build(lambda: fixtures.simple_cubic("M2", 2.0),
                      element_size=1.0)
        embedded = unit.instance.sets["NSET_POINT_1"].nodes[0].label
        unit._embedded_region_nodes = lambda: {embedded}
        _, node = unit.select_rigid_body_anchor()
        self.assertNotEqual(node.label, embedded)


class TestPeriodicBoundaryConditions(AbaqusTestCase):
    """Test construction and checks for periodic boundary conditions."""

    def test_nonmatching_boundary_mesh_is_rejected(self):
        """Periodic constraints require one-to-one boundary node pairs."""
        fixtures.simple_cubic("PBC_NONMATCHING", length=2.0)
        rve = GmshRVE("PBC_NONMATCHING")
        rve.generate_mesh(element_size=0.7)
        unit = AbaqusRVE(rve)
        unit.model.StaticStep(name="LOAD", previous="Initial")

        self.assertFalse(unit.periodic_mesh)
        self.assertRaises(RuntimeError,
                          unit.apply_periodic_displacement_bc,
                          "LOAD", _uniaxial_history())

    def test_one_sided_embedded_pair_is_rejected(self):
        """A periodic pair cannot contain only one eliminated translation."""
        unit = _build(lambda: fixtures.plus_lattice_2d("PBC_EMB", 2.0))
        unit.model.StaticStep(name="LOAD", previous="Initial")
        embedded = unit.part.sets["NSET_EDGE_2"].nodes[0].label
        unit._embedded_region_nodes = lambda: {embedded}
        self.assertRaises(RuntimeError,
                          unit.apply_periodic_displacement_bc,
                          "LOAD", _uniaxial_history())

    def test_planar_traction_bc_uses_three_controls(self):
        """Planar traction conditions create controls and constraints."""
        unit = _build(lambda: fixtures.square_lattice("PBC_STRESS_2D", 1.0))
        unit.model.StaticStep(name="LOAD", previous="Initial", nlgeom=OFF)

        def stress_history(time):
            """Return stress data with an unused out-of-plane component."""
            stress = np.zeros((3, 3))
            stress[0, 0] = time
            stress[2, 2] = 0.5*time
            return stress

        history = LoadHistory(np.array([0.0, 1.0]), stress_history)
        unit.apply_periodic_traction_bc("LOAD", history)

        basis_sum = sum(
            control["basis"] for control in unit._macroscopic_controls)
        np.testing.assert_array_equal(
            basis_sum, np.array([[1.0, 0.5], [0.5, 1.0]]))
        self.assertEqual(len(unit._macroscopic_controls), 3)
        self.assertEqual(len(unit.model.loads), 3)
        self.assertTrue(any(
            name.startswith("PBC_")
            for name in unit.model.constraints.keys()))

    def test_planar_finite_strain_traction_bc_fixes_rotation(self):
        """Planar finite-strain tractions use an upper-triangular basis."""
        unit = _build(lambda: fixtures.square_lattice("PBC_STRESS_NL", 1.0))
        unit.model.StaticStep(name="LOAD", previous="Initial", nlgeom=ON)

        def stress_history(time):
            """Return a nonsymmetric in-plane nominal stress."""
            stress = np.zeros((3, 3))
            stress[0, 1] = time
            return stress

        history = LoadHistory(np.array([0.0, 1.0]), stress_history)
        unit.apply_periodic_traction_bc("LOAD", history)

        basis_sum = sum(
            control["basis"] for control in unit._macroscopic_controls)
        np.testing.assert_array_equal(
            basis_sum, np.array([[1.0, 1.0], [0.0, 1.0]]))
        self.assertEqual(len(unit._macroscopic_controls), 3)
        self.assertEqual(len(unit.model.loads), 3)

    def test_finite_strain_traction_bc_fixes_rotation(self):
        """Finite-strain tractions fix the macroscopic rigid rotation."""
        unit = _build(lambda: fixtures.solid_cube("PBC_NLGEOM", 1.0))
        unit.model.StaticStep(name="LOAD", previous="Initial", nlgeom=ON)

        def stress_history(time):
            """Return a full nonsymmetric nominal-stress tensor."""
            stress = np.arange(1.0, 10.0).reshape((3, 3))
            return time*stress

        history = LoadHistory(np.array([0.0, 1.0]), stress_history)
        unit.apply_periodic_traction_bc("LOAD", history)

        basis_sum = sum(
            control["basis"] for control in unit._macroscopic_controls)
        np.testing.assert_array_equal(
            basis_sum, np.triu(np.ones((3, 3))))
        self.assertEqual(len(unit._macroscopic_controls), 6)
        self.assertEqual(len(unit.model.loads), 6)


class TestSectionRadius(AbaqusTestCase):
    """Test beam and truss section assignment metadata."""

    def test_beam_section_records_the_radius(self):
        """Beam-section assignment records its circular radius."""
        unit = _build(lambda: fixtures.simple_cubic("N", 2.0))
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_beam_section("STRUTS", "MAT", 0.07)
        self.assertAlmostEqual(unit._section_radius["STRUTS"], 0.07)

    def test_truss_section_records_the_equivalent_radius(self):
        """Truss assignment records the radius equivalent to its area."""
        unit = _build(lambda: fixtures.simple_cubic("O", 2.0))
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        area = 0.05
        unit.assign_truss_section("STRUTS", "MAT", area)
        self.assertAlmostEqual(unit._section_radius["STRUTS"],
                               (area/np.pi)**0.5)

    def test_beam_section_is_integrated_during_analysis(self):
        """Check default integration and section Poisson's ratio."""
        unit = _build(lambda: fixtures.simple_cubic("P", 2.0))
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_beam_section("STRUTS", "MAT", 0.07)
        self.assertEqual(unit.model.sections["STRUTS"].integration,
                         DURING_ANALYSIS)
        self.assertEqual(unit.model.sections["STRUTS"].poissonRatio, 0.0)

    def test_beam_section_can_be_pre_integrated(self):
        """pre_integrate=True pre-integrates the beam section."""
        unit = _build(lambda: fixtures.simple_cubic("Q", 2.0))
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_beam_section("STRUTS", "MAT", 0.07, pre_integrate=True)
        self.assertEqual(unit.model.sections["STRUTS"].integration,
                         BEFORE_ANALYSIS)

    def test_beam_section_accepts_poisson_ratio(self):
        """Pass the section Poisson's ratio independently of the material."""
        unit = _build(lambda: fixtures.simple_cubic("BEAM_NU", 2.0))
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_beam_section("STRUTS", "MAT", 0.07, poisson_ratio=0.2)
        self.assertAlmostEqual(unit.model.sections["STRUTS"].poissonRatio,
                               0.2)


class TestShellSection(AbaqusTestCase):
    """Test shell-section integration options."""

    def test_shell_section_is_integrated_during_analysis(self):
        """Shell sections are integrated during analysis by default."""
        unit = _build(lambda: fixtures.parallel_plates_3d("SHS", 2.0),
                      element_size=1.0)
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_shell_section("SHELLS", "MAT", 0.05)
        section = unit.model.sections["SHELLS"]
        self.assertEqual(section.preIntegrate, OFF)
        self.assertAlmostEqual(section.thickness, 0.05)

    def test_shell_section_can_be_pre_integrated(self):
        """pre_integrate=True pre-integrates the section (preIntegrate ON)."""
        unit = _build(lambda: fixtures.parallel_plates_3d("SHP", 2.0),
                      element_size=1.0)
        material = unit.model.Material(name="MAT")
        material.Elastic(table=[[1.0, 0.3]])
        unit.assign_shell_section("SHELLS", "MAT", 0.05, pre_integrate=True)
        self.assertEqual(unit.model.sections["SHELLS"].preIntegrate, ON)


class TestAffineBoundaryConditions(AbaqusTestCase):
    """Test applicability of affine displacement boundary conditions."""

    def test_beam_elements_are_rejected(self):
        """Affine displacement BCs reject beam rotational DOFs."""
        unit = _build(lambda: fixtures.simple_cubic("AF1", 2.0))
        material = unit.model.Material(name="M")
        material.Elastic(table=[[210.0, 0.3]])
        unit.assign_beam_section("STRUTS", "M", 0.05)
        unit.model.StaticStep(name="LOAD", previous="Initial")
        self.assertRaises(NotImplementedError,
                          unit.apply_affine_displacement_bc,
                          "LOAD", _uniaxial_history())

    def test_warping_elements_are_rejected(self):
        """RVE construction rejects elements with warping DOFs."""
        self.assertRaises(NotImplementedError,
                          _build,
                          lambda: fixtures.simple_cubic("AF2", 2.0),
                          custom_types={1: "B31OS"})

    def test_continuum_is_supported(self):
        """Affine displacement BCs support pure continuum RVEs."""
        unit = _build(lambda: fixtures.solid_cube("AF3", 1.0))
        material = unit.model.Material(name="M")
        material.Elastic(table=[[100.0, 0.3]])
        unit.assign_solid_section("SOLID", "M")
        unit.model.StaticStep(name="LOAD", previous="Initial")
        unit.apply_affine_displacement_bc("LOAD", _uniaxial_history())
        has_dirichlet = any(
            name.startswith("DIRICHLET_")
            for name in unit.model.boundaryConditions.keys())
        self.assertTrue(has_dirichlet)

        reference_points = [
            name for name in unit.model.rootAssembly.instances.keys()
            if name.startswith("REFERENCE_POINT_MACRO_")]
        self.assertEqual(len(reference_points), 3)
        self.assertEqual(len(unit.model.amplitudes), 9)
        self.assertEqual(
            len(unit.model.constraints),
            3 * len(unit.instance.sets["NSET_BOUNDARY_NODES"].nodes))
