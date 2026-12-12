"""Command-line entry points."""
import argparse
import json
from pathlib import Path

from .planar import reference
from .scene import load, validate


def main(argv=None):
    parser = argparse.ArgumentParser(description="Synthetic planar structural–optical interface checks")
    parser.add_argument("operation", choices=("validate", "reference", "trace"))
    parser.add_argument("scene", type=Path)
    parser.add_argument("--runtime", type=Path)
    parser.add_argument("--seed", type=int, default=2029)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args(argv)
    if args.operation == "trace" and args.runtime is None:
        parser.error("trace requires --runtime")
    doc = load(args.scene)
    if args.operation == "validate":
        result = {"facets": [facet.identifier for facet in validate(doc)]}
    elif args.operation == "reference":
        result = reference(doc)
    else:
        from .soltrace import run
        result = run(doc, args.runtime, args.seed, args.output)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
