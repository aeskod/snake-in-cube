# Longest induced path in the 6 × 6 × 6 grid

**The maximum is 114 vertices (113 edges).** This is a computational result.
The [ordered coordinates](path.json) establish the lower bound. An
[exhaustive C program](proof/snake.c) excludes 115 vertices. Every longer
induced path would have an induced prefix on 115 vertices.

## 3D view

![Orthographic 3D view of the 114-vertex path](preview-3d.svg)

[Download the interactive viewer](https://raw.githubusercontent.com/aeskod/snake-6x6x6/main/viewer.html) and open it in a browser to rotate the path and step through it.

## Layer view

![Six horizontal slices of the 114-vertex induced path](preview.svg)

Each panel is a horizontal layer. Lines connect consecutive vertices in that
layer; triangles indicate a connection to the layer above or below. See
[viewer.html](viewer.html) for an offline rotatable 3D view.

## What counts as a snake?

The graph is the Cartesian product of three six-vertex paths, with vertices
in {0, 1, 2, 3, 4, 5}³. There is no wraparound. A snake is an ordered list
of distinct vertices p₀, …, pₙ₋₁ satisfying, for every i < j,

    |xᵢ − xⱼ| + |yᵢ − yⱼ| + |zᵢ − zⱼ| = 1   if and only if   j = i + 1.

Cubes may touch along an edge or at a corner. A shared face is allowed only
for consecutive cubes. We count occupied cells, including both endpoints.

## Check the 114 vertices

Run these commands from the repository root with Python 3 on your PATH.
If your interpreter is called `python3` or `py`, use that name in place of
`python`. [verify.py](verify.py) uses only
the Python 3 standard library. It checks bounds, integrality, distinctness
and all 6,441 pairs directly, independently of the search.

~~~sh
python verify.py
python -B -m unittest -v
~~~

A valid run prints the following line.

~~~text
OK: 114 vertices, 113 edges, 6441 pairs. [4, 3, 2] to [2, 3, 3]
~~~

The file [path.json](path.json) is a JSON array of zero-based [x, y, z]
triples in traversal order. Open [viewer.html](viewer.html) locally in a
modern browser with JavaScript enabled. Drag or focus the view and use the
arrow keys to rotate it. The slider reveals the path one vertex at a time.
The viewer works offline. A unit test checks that its embedded coordinates
match the JSON file.

## Reproduce the upper bound

The complete exclusion needs just [proof/snake.c](proof/snake.c) and
[proof/weights.h](proof/weights.h). Use a 64-bit C11 compiler with 32-bit
int. The program runs on one thread and builds all octants and indices
from scratch. The integer weights are checked during the run. No external
solver, saved search tables or network access is needed.

**Windows PowerShell with Zig on PATH**

~~~powershell
zig cc -std=c11 -O3 -Wall -Wextra -pedantic proof/snake.c -o snake.exe
if ($LASTEXITCODE) { throw 'Build failed' }
.\snake.exe 115
if ($LASTEXITCODE) { throw 'Exclusion failed' }
~~~

**Unix-like systems with a C11 compiler**

~~~sh
cc -std=c11 -O3 -Wall -Wextra -pedantic proof/snake.c -o snake && ./snake 115
~~~

A successful run exits with status zero and ends with
`EXCLUDED 115 vertices`. An interrupted run or an error proves nothing.
The [proof guide](proof/PROOF.md) explains why the generation, symmetry
reductions and pruning cover every possible path.

### Positive control

The optional, more expensive control uses the same search at 114. It emits
one path as JSON on standard output, with progress and counters on standard
error. Check this newly found path with the independent validator. The path
may differ from the one in the repository.

~~~powershell
.\snake.exe 114 | Set-Content -Encoding ascii control.json
if ($LASTEXITCODE) { throw 'Control search failed' }
python verify.py control.json
~~~

On a Unix-like system use `./snake 114 > control.json && python3 verify.py control.json`.

## Reference runs

| Counter | Exclusion at 115 | Control at 114 |
|---|---:|---:|
| Minimum octant size | 11 | 10 |
| Local configurations checked | 21,226,167 | 29,116,212 |
| Retained octant patterns | 8,550,493 | 18,882,287 |
| Eligible first octants | 49,590 | 91,461 |
| Front halves after bounds | 614,484 | 11,836,897 |
| Compatible full assignments | 0 | 1,072 |
| Connected assignments | 0 | 228 |

Counts include symmetry and search duplicates. The 228 hits do not count
distinct snakes up to symmetry.

One Windows x64 run with Zig 0.17.1 and Python 3.12.14 took about 12 seconds
for 115 and 194 seconds for 114, excluding compilation. Peak working sets were
about 535 MiB and 998 MiB respectively. Times and memory use vary. The Unix commands
are provided for portability and have not been run on a Unix host.

## Background and disclosure

Roy van Rijn reported a 102-cell example for this grid in his December 2022
[Mathematics Stack Exchange question](https://math.stackexchange.com/questions/4592420/longest-path-snake-in-2d-and-3d-space).
He also shared an [interactive view of that example](https://www.royvanrijn.com/polycube/6x6x6.html).
He described it as a construction whose optimality he had not checked exhaustively.

OpenAI Codex and AI agents contributed to the search, the octant bounds,
implementation, verification, visualization and writing. The upper bound relies
on an exhaustive computation. This repository makes no claim of priority.
