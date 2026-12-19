"""Verify an ordered list of 114 cells independently of the search."""
import json
import sys
from pathlib import Path


def verify(path):
    if not isinstance(path, list) or len(path) != 114:
        raise ValueError("expected an array of 114 cells")
    for i, p in enumerate(path):
        if (not isinstance(p, list) or len(p) != 3 or
                any(type(x) is not int or not 0 <= x < 6 for x in p)):
            raise ValueError(f"invalid coordinate at index {i}")
        for j in range(i):
            distance = sum(abs(x - y) for x, y in zip(p, path[j]))
            if distance == 0:
                raise ValueError(f"repeated cell at indices {j}, {i}")
            if (distance == 1) != (i == j + 1):
                raise ValueError(f"invalid adjacency at indices {j}, {i}")


if __name__ == "__main__":
    if len(sys.argv) > 2:
        sys.exit("usage: python verify.py [path.json]")
    source = Path(sys.argv[1]) if len(sys.argv) == 2 else Path(__file__).with_name("path.json")
    try:
        cells = json.loads(source.read_text(encoding="utf-8"))
        verify(cells)
    except (OSError, ValueError) as error:
        sys.exit(f"FAILED: {error}")
    print(f"OK: 114 vertices, 113 edges, 6441 pairs. {cells[0]} to {cells[-1]}")
