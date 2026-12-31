"""One case-selected adapter, composing the two tutorial implementations."""
from collections.abc import Mapping
from pathlib import Path


def build_problem(problem_type, options):
    # Import the real installed loader/compositor rather than relying on
    # implicit sys.path changes or duplicating the projection mathematics.
    from csf.cuf.problem.problem_api import compose_problem, load_problem_adapter

    if problem_type != "tutorial_point_force_start_clamp":
        raise ValueError("Expected tutorial_point_force_start_clamp")
    if not isinstance(options, Mapping) or set(options) != {
        "x_fraction", "point", "components", "location"
    }:
        raise ValueError("Expected x_fraction, point, components and location")

    directory = Path(__file__).resolve().parent
    load_module = load_problem_adapter(directory / "point_force.py")
    clamp_module = load_problem_adapter(directory / "start_clamp.py")
    load_options = {key: options[key]
                    for key in ("x_fraction", "point", "components")}
    constraint_options = {"location": options["location"]}
    load = load_module.build_problem("composite", load_options)
    clamp = clamp_module.build_problem("composite", constraint_options)
    return compose_problem(load, clamp)
