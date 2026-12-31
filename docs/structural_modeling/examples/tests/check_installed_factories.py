"""Smoke check of the actual installed case, problem and adapter factories."""
from pathlib import Path
import argparse

def construct(path):
    # Import inside the check so missing software interfaces are reported
    # for the selected case, just like missing adapter modules.
    from csf.cuf.case import load_case
    from csf.cuf.problem.problem_api import load_problem, load_problem_adapter

    case = load_case(path)
    definition = load_problem(case.problem_path)
    if not definition.model_path.is_file():
        raise FileNotFoundError(definition.model_path)
    if definition.problem_type == "composite":
        if any((case.problem_adapter_path, case.problem_load_adapter_path,
                case.problem_constraint_adapter_path)):
            raise ValueError("A composite problem must not have case-level adapters")
        from csf.cuf.problem.problem_api import build_local_composite_problem
        result = build_local_composite_problem(definition)
    elif case.problem_adapter_path is not None:
        module = load_problem_adapter(case.problem_adapter_path)
        result = module.build_problem(definition.problem_type, definition.problem_options)
    else:
        from csf.cuf.problem.problem_api import compose_problem
        load = load_problem_adapter(case.problem_load_adapter_path)
        constraint = load_problem_adapter(case.problem_constraint_adapter_path)
        result = compose_problem(
            load.build_problem(definition.problem_type, definition.problem_options),
            constraint.build_problem(definition.problem_type, definition.problem_options),
        )
    for name in ("build_load_vector", "build_constraints"):
        if not callable(getattr(result, name, None)):
            raise TypeError(f"Missing problem method: {name}")
    return result, definition.model_path


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    selection = parser.add_mutually_exclusive_group()
    selection.add_argument(
        "--route", choices=("builtin", "split", "combined"), action="append",
        help="Repeat to select more than one teaching route",
    )
    selection.add_argument(
        "--case", type=Path, action="append",
        help="Check any case path; repeat to check several independent cases",
    )
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    if args.case:
        selected = [(str(path), path.resolve()) for path in args.case]
    else:
        routes = args.route or ("builtin", "split", "combined")
        selected = [
            (route, root / "cases" / f"square_axial_{route}.yaml")
            for route in routes
        ]

    model_paths = []
    failed = []
    for label, path in selected:
        try:
            _, model_path = construct(path)
            model_paths.append(model_path)
            print(f"{label}: problem factory OK; physical model: {model_path}")
        except Exception as error:
            failed.append(label)
            print(f"{label}: {type(error).__name__}: {error}")
    # Only the three fixed teaching configurations must share geometry.
    if not args.case and len(set(model_paths)) > 1:
        raise AssertionError("The tutorial cases must share one physical model")
    if failed:
        raise SystemExit("Failed checks: " + ", ".join(failed))
    print("All selected factory checks passed.")


if __name__ == "__main__":
    main()
