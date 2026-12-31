"""Teaching adapter: zero all active coefficients at the first node.

Scope: interpolatory longitudinal endpoints with independent transverse
endpoint traces, such as the one-domain square Lagrange example. This is
not the library's sampled physical trace clamp for arbitrary bases.
"""
from collections.abc import Mapping

import numpy as np


class StartClamp:
    def physical_boundary_condition(self):
        return {"kind": "full_section_clamp", "location": "start"}

    def build_constraints(
        self, *, assembled, mesh, basis, longitudinal_integrator,
    ):
        # This known nodal approximation has independent start traces.
        # No integration or physical geometry query is needed.
        del mesh, basis, longitudinal_integrator
        from csf.cuf.problem.point_bc import LinearConstraintSystem

        layout = assembled.dof_layout
        node = 0
        active_terms = tuple(layout.active_terms(node))
        if not active_terms:
            raise ValueError("The initial node has no active terms")
        row_count = 3 * len(active_terms)
        matrix = np.zeros((row_count, layout.total_dofs), dtype=float)
        rhs = np.zeros(row_count, dtype=float)

        row = 0
        for local_term, _ in enumerate(active_terms, start=1):
            for component in (0, 1, 2):
                column = layout.index(
                    node=node, tau=local_term, component=component,
                )
                matrix[row, column] = 1.0
                row += 1
        return LinearConstraintSystem(
            matrix=matrix, rhs=rhs, constraints=(None,) * row_count
        )


def build_problem(problem_type, options):
    if problem_type != "composite":
        raise ValueError("Expected problem.type: composite")
    if not isinstance(options, Mapping) or set(options) != {"location"}:
        raise ValueError("Expected the location option")
    if options["location"] != "start":
        raise ValueError("This tutorial supports only location: start")
    return StartClamp()
