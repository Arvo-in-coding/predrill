"""Plan connector vias from PCB geometry and Constraint Manager exports."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory

from outer_adapter import plans_from_exports

ROOT = Path(__file__).resolve().parent
WRITE_ORIGINAL = False


def read_export(path):
    raw = path.read_bytes()
    value = json.loads(raw.decode("utf-8-sig"))
    if not isinstance(value, dict):
        raise ValueError(f"{path} must contain a JSON object")
    return value, sha256(raw).hexdigest()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=Path, default=ROOT / "input/pcb_geometry.json")
    parser.add_argument("--constraints", type=Path, default=ROOT / "input/pcb_constraints_p85.json")
    parser.add_argument("--connector", default="J4800")
    parser.add_argument("--step", type=float, default=0.005)
    parser.add_argument("--keepin-gap", type=float, default=0.04)
    destination = parser.add_mutually_exclusive_group()
    destination.add_argument("--output-dir", type=Path, default=ROOT / "output")
    destination.add_argument("--output", type=Path, help="Override the expanded plan filename")
    args = parser.parse_args(argv)
    expanded_path = args.output or args.output_dir / "outer_plan.json"
    original_path = expanded_path.with_name("via_plan.json")
    try:
        paths = [original_path, expanded_path] if WRITE_ORIGINAL else [expanded_path]
        resolved = {p.resolve() for p in paths}
        if len(resolved) != len(paths) or resolved & {args.geometry.resolve(), args.constraints.resolve()}:
            raise ValueError("Input and output files must have distinct paths")
        if any(p.is_dir() for p in paths):
            raise ValueError("An output file path points to a directory")
        geometry, geometry_hash = read_export(args.geometry)
        constraints, constraints_hash = read_export(args.constraints)
        print(f"Planning {args.connector}...", flush=True)
        original, result = plans_from_exports(geometry, constraints, args.connector,
                                              step=args.step, keepin_gap=args.keepin_gap)
        plans = [original, result] if WRITE_ORIGINAL else [result]
        expanded_path.parent.mkdir(parents=True, exist_ok=True)
        with TemporaryDirectory(dir=expanded_path.parent) as temp:
            for path, plan in zip(paths, plans, strict=True):
                plan["source_sha256"] = {"pcb_geometry.json": geometry_hash,
                                         "pcb_constraints_p85.json": constraints_hash}
                (Path(temp) / path.name).write_text(
                    json.dumps(plan, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")
            for path in paths:
                (Path(temp) / path.name).replace(path)
    except (OSError, ValueError, KeyError) as exc:
        print(str(exc), file=sys.stderr)
        return 3
    outer = result["outer_layout"]
    for path, plan in zip(paths, plans, strict=True):
        print(f"{plan['status']} | {len(plan['vias'])} board vias | {path}")
    for side, row in outer.get("layout_report", {}).items():
        print(f"{side}: {len(row['after'])} vias, outward {row['displacement']:.3f} mm")
    for issue in outer["unresolved"]:
        print(f"{issue['reason_code']} {issue['item_id']}: {issue['message']}", file=sys.stderr)
    return 0 if result["status"] == "proposed_geometry" else 2


if __name__ == "__main__":
    raise SystemExit(main())
