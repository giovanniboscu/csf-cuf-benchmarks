"""Algebraic contract tests using small test doubles; not a solver validation."""
from dataclasses import dataclass
import importlib.util
from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace
import unittest
from unittest.mock import patch

import numpy as np

DIRECTORY = Path(__file__).resolve().parents[1] / "adapters"


def load_module(name):
    spec = importlib.util.spec_from_file_location(name, DIRECTORY / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


point_force = load_module("point_force")
start_clamp = load_module("start_clamp")
combined = load_module("combined")


class Element:
    def __init__(self, x_start, x_end, node_ids):
        self.x_start, self.x_end, self.node_ids = x_start, x_end, node_ids

    @staticmethod
    def shape_values(xi):
        return [(1 - xi) / 2, (1 + xi) / 2]


class Layout:
    """Node 0 has catalogue term 1; node 1 has 1 and 4; node 2 has 4."""
    terms = ((1,), (1, 4), (4,))
    total_dofs = 12

    def active_terms(self, node):
        return self.terms[node]

    def index(self, *, node, tau, component):
        if not 1 <= tau <= len(self.terms[node]) or component not in (0, 1, 2):
            raise IndexError("local term index or component out of range")
        return 3 * (sum(len(t) for t in self.terms[:node]) + tau - 1) + component


class Basis:
    def value(self, tau, y, z, *, x):
        # Deliberately nonconstant in x: tests would catch an ignored x.
        return {1: 1.0, 4: 0.2 + x}[tau]


@dataclass
class FakeLinearConstraintSystem:
    matrix: object
    rhs: object
    constraints: tuple


def constraint_module():
    module = ModuleType("csf.cuf.problem.point_bc")
    module.LinearConstraintSystem = FakeLinearConstraintSystem
    return module


def factory_module():
    module = ModuleType("csf.cuf.problem.problem_api")
    # Minimal independent double of the public interface used by combined.py.
    module.load_problem_adapter = lambda path: load_module(Path(path).stem)
    module.compose_problem = lambda load, clamp: SimpleNamespace(
        build_load_vector=load.build_load_vector,
        build_constraints=clamp.build_constraints,
    )
    return module


class AdapterTests(unittest.TestCase):
    def setUp(self):
        self.layout = Layout()
        self.mesh = SimpleNamespace(
            x_start=0.0, x_end=1.0,
            elements=(Element(0, .5, (0, 1)), Element(.5, 1, (1, 2))),
        )
        self.load_args = dict(
            section_provider=None, basis=Basis(), mesh=self.mesh,
            dof_layout=self.layout, longitudinal_integrator=None, x0=0., x1=1.,
        )
        self.constraint_args = dict(
            assembled=SimpleNamespace(dof_layout=self.layout),
            mesh=self.mesh, basis=Basis(), longitudinal_integrator=None,
        )

    def force(self, fraction):
        return point_force.build_problem("composite", {
            "x_fraction":fraction, "point":{"y":0., "z":0.},
            "components":{"z":100.},
        })

    def test_interior_force_uses_local_terms(self):
        vector, state = self.force(.25).build_load_vector(**self.load_args)
        expected = np.zeros(12)
        expected[2] = 50.
        expected[5] = 50.
        expected[8] = 22.5  # local term 2 is catalogue term 4
        np.testing.assert_allclose(vector, expected)
        self.assertEqual(state.x, .25)

    def test_virtual_work(self):
        vector, _ = self.force(.25).build_load_vector(**self.load_args)
        virtual_coefficients = np.arange(12, dtype=float)
        # Reconstruct the z displacement at the load position independently.
        virtual_displacement = .5 * 2 + .5 * (5 + .45 * 8)
        self.assertAlmostEqual(vector @ virtual_coefficients,
                               100. * virtual_displacement)

    def test_shared_node_loaded_once(self):
        vector, _ = self.force(.5).build_load_vector(**self.load_args)
        expected = np.zeros(12)
        expected[5] = 100.
        expected[8] = 70.
        np.testing.assert_allclose(vector, expected)

    def test_end_force(self):
        vector, _ = self.force(1.0).build_load_vector(**self.load_args)
        expected = np.zeros(12)
        expected[11] = 120.
        np.testing.assert_allclose(vector, expected)

    def test_physical_descriptor(self):
        descriptor, = self.force(.5).physical_point_loads(
            section_provider=None, x0=2., x1=6.)
        self.assertEqual(descriptor["point"], (4., 0., 0.))
        self.assertEqual(descriptor["force"], (0., 0., 100.))

    def test_clamp_constrains_only_start_active_coefficients(self):
        with patch.dict(sys.modules, {"csf.cuf.problem.point_bc": constraint_module()}):
            clamp = start_clamp.build_problem("composite", {"location":"start"})
            system = clamp.build_constraints(**self.constraint_args)
        expected = np.zeros((3, 12))
        expected[:, :3] = np.eye(3)
        np.testing.assert_array_equal(system.matrix, expected)
        np.testing.assert_array_equal(system.rhs, np.zeros(3))

    def test_combined_factory_equals_separate(self):
        with patch.dict(sys.modules, {
            "csf.cuf.problem.problem_api": factory_module(),
            "csf.cuf.problem.point_bc": constraint_module(),
        }):
            pair = combined.build_problem("tutorial_point_force_start_clamp", {
                "x_fraction":.25, "point":{"y":0., "z":0.},
                "components":{"z":100.}, "location":"start",
            })
            f1, _ = pair.build_load_vector(**self.load_args)
            f2, _ = self.force(.25).build_load_vector(**self.load_args)
            np.testing.assert_allclose(f1, f2)
            a1 = pair.build_constraints(**self.constraint_args)
            a2 = start_clamp.build_problem("composite", {"location":"start"}).build_constraints(
                **self.constraint_args)
            np.testing.assert_array_equal(a1.matrix, a2.matrix)

    def test_bad_options_rejected(self):
        for bad in (-1, 2, float("nan"), True):
            with self.assertRaises((ValueError,TypeError)):
                self.force(bad)
        with self.assertRaises(ValueError):
            start_clamp.build_problem("composite", {"location":"end"})
        with self.assertRaises(ValueError):
            point_force.build_problem("composite", {
               "x_fraction":.5, "point":{"y":0., "z":0.}, "components":{"z":0.},
            })


if __name__ == "__main__":
    unittest.main(verbosity=2)
