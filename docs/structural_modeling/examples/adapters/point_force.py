"""Teaching adapter: one physical point force.

This example intentionally does not implement a general point-in-polygon test.
The caller must check that the transverse point belongs to the physical section.
"""
from collections.abc import Mapping
import math
from types import SimpleNamespace

import numpy as np


def _number(value, name):
    """Accept finite numerical data, but not a boolean."""
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite number")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite")
    return number


class PointForce:
    def __init__(self, x_fraction, y, z, components):
        self.x_fraction = x_fraction
        self.y = y
        self.z = z
        self.components = dict(components)

    physical_load_definition = "concentrated_point_force"

    def physical_point_loads(self, *, section_provider, x0, x1):
        """Return one physical point and its force in model units."""
        del section_provider
        x = x0 + self.x_fraction * (x1 - x0)
        return ({"point": (x, self.y, self.z),
                 "force": tuple(self.components.get(c, 0.0)
                                for c in ("x", "y", "z"))},)

    def build_load_vector(
        self, *, section_provider, basis, mesh, dof_layout,
        longitudinal_integrator, x0, x1,
    ):
        # A concentrated force needs evaluation, not numerical integration.
        # The supplied physical transverse point must have been checked.
        del section_provider, longitudinal_integrator
        x0, x1 = float(x0), float(x1)
        if not (math.isfinite(x0) and math.isfinite(x1) and x1 > x0):
            raise ValueError("Invalid physical longitudinal interval")
        x = x0 + self.x_fraction * (x1 - x0)
        tolerance = 1e-12 * max(1.0, abs(x0), abs(x1))
        if (abs(float(mesh.x_start) - x0) > tolerance or
                abs(float(mesh.x_end) - x1) > tolerance):
            raise ValueError("Mesh and physical longitudinal domains differ")

        # Select exactly one element, including a force on a shared node.
        # For an interface, use the element on the right; the last end
        # belongs to the final element.
        if abs(x - float(mesh.x_start)) <= tolerance:
            x = float(mesh.x_start)
        elif abs(x - float(mesh.x_end)) <= tolerance:
            x = float(mesh.x_end)
        selected = None
        for position, element in enumerate(mesh.elements):
            left, right = float(element.x_start), float(element.x_end)
            last = position == len(mesh.elements) - 1
            right_ok = x <= right + tolerance if last else x < right - tolerance
            if left - tolerance <= x and right_ok:
                selected = element
                break
        if selected is None:
            # Fallback for tiny roundoff at an interface.
            for element in mesh.elements:
                if element.x_start - tolerance <= x <= element.x_end + tolerance:
                    selected = element
                    break
        if selected is None:
            raise ValueError("Point force is outside the longitudinal mesh")
        left, right = float(selected.x_start), float(selected.x_end)
        if right <= left:
            raise ValueError("Invalid longitudinal element")
        # Map the physical position to the element interval [-1, 1].
        xi = (2.0 * x - left - right) / (right - left)
        shape = np.asarray(selected.shape_values(xi), dtype=float)
        if shape.shape != (len(selected.node_ids),) or not np.isfinite(shape).all():
            raise ValueError("Invalid longitudinal shape values")

        vector = np.zeros(dof_layout.total_dofs, dtype=float)
        component_numbers = {"x": 0, "y": 1, "z": 2}
        # Catalogue numbers and local coefficient positions are different.
        for a, node in enumerate(selected.node_ids):
            if shape[a] == 0.0:
                continue
            for local_term, catalogue_term in enumerate(
                dof_layout.active_terms(node), start=1
            ):
                factor = float(basis.value(catalogue_term, self.y, self.z, x=x))
                if not math.isfinite(factor):
                    raise ValueError("Nonfinite transverse basis value")
                for component, force in self.components.items():
                    column = dof_layout.index(
                        node=node, tau=local_term,
                        component=component_numbers[component],
                    )
                    vector[column] += shape[a] * factor * force
        if not np.isfinite(vector).all():
            raise ValueError("Nonfinite generalized load vector")
        state = SimpleNamespace(
            x=x, y=self.y, z=self.z,
            components=tuple(self.components.items()),
        )
        return vector, state

    def tracked_points(self, section_provider, x):
        """Name a transverse observation position for optional reporting."""
        del section_provider, x
        return (("point_load", self.y, self.z),)


def build_problem(problem_type, options):
    """Factory used by the loader, with this component's own options."""
    if problem_type != "composite":
        raise ValueError("Expected problem.type: composite")
    if not isinstance(options, Mapping) or set(options) != {
        "x_fraction", "point", "components"
    }:
        raise ValueError("Expected x_fraction, point and components")
    fraction = _number(options["x_fraction"], "x_fraction")
    if not 0.0 <= fraction <= 1.0:
        raise ValueError("x_fraction must lie in [0, 1]")
    point = options["point"]
    if not isinstance(point, Mapping) or set(point) != {"y", "z"}:
        raise ValueError("point must contain y and z")
    components = options["components"]
    if (not isinstance(components, Mapping) or not components
            or set(components) - {"x", "y", "z"}):
        raise ValueError("components must contain x, y and/or z")
    forces = {key: _number(value, f"components.{key}")
              for key, value in components.items()}
    if not any(forces.values()):
        raise ValueError("At least one force must be nonzero")
    return PointForce(fraction, _number(point["y"], "point.y"),
                      _number(point["z"], "point.z"), forces)
