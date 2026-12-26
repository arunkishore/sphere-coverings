# Method: how each radius is certified, and where each set came from

The programs named here are in `code/`.

**What is claimed.** For each file listed in `coverings.csv`, take its N lines as exact decimal vectors
and divide each by its exact length. This gives N points on the unit sphere. The claim is:
every point of the sphere is within `BOUND` degrees of at least one of them, where `BOUND` is the
`radius_deg` in `coverings.csv`. Nothing is claimed about optimality: a better arrangement may exist.

## The argument

Join the points into spherical triangles. For a triangle T = (a, b, c) let R(T) be the angular
radius of the circle through its corners:

    cos R(T) = det(a, b, c) / |a x b + b x c + c x a|

**Step 1: a triangle is covered by its own corners.** If R(T) < 90 degrees, every x in T is within
R(T) of a, b or c.

*Proof.* Let o be the centre of the circle. Project from the centre of the sphere onto the plane
touching it at o: arcs of great circles become straight segments and the circle becomes a circle
around o, so "inside", "across" and "crosses" below can be read off the flat picture. If o is in T,
T is the union of the triangles oab, obc, oca. If not, o is beyond exactly one edge, say ab
(in the flat picture, the edge opposite the obtuse angle). Then c
is on the arc on the far side of ab from o, which is the shorter arc from a to b, and that arc lies
inside the angle aob. So segment oc crosses ab, and T is contained in the union of oac and ocb. It
is therefore enough to treat a triangle opq with |op| = |oq| = R. Let m be the midpoint of pq.
Triangle opm has corners at distance R, 0 and |pq|/2 <= R from p (triangle inequality through o). A
cap of radius R < 90 degrees around p is geodesically convex, so it contains all of opm. By symmetry
the cap around q contains oqm. These two halves make up opq. QED

**Step 2: the triangles cover the sphere.** `certify.py` checks that
1. det(a, b, c) > 0 for every triangle (so it is a proper triangle inside an open half-sphere, with
   its corners in anticlockwise order seen from outside, and R(T) < 90 degrees);
2. every directed edge is used exactly once and its reverse exactly once;
3. every point is a corner of some triangle, so the list is not empty.

By check 2, crossing any edge away from the corners leaves one triangle and enters another on the
other side (check 1 fixes the sides). If several edges overlap there, this holds for each of them
separately. So the number d of triangles over a point is the same for all points not on an
edge, and d = (sum of the triangle areas)/4pi > 0, so d >= 1. The triangles therefore cover every
point that is not on an edge. A finite union of closed triangles is closed, so they cover every
point. (The program also checks that the total area is between 2pi and 6pi, so d = 1. The upper
bound does not need this, nor does it need the triangles to form a single connected surface.)

**Conclusion.** The covering radius is at most max R(T) over all triangles.

## Why rounding cannot spoil it

The triangle list comes from an ordinary floating-point hull program and is not trusted; checks 1
and 2 validate it. Every number that enters a check (normalised points, determinants, square roots,
areas, cos BOUND) is an interval with 50 digits and outward rounding (`mpmath.iv`), and a check
passes only if the whole interval satisfies it. The final comparison is
cos R(T) >= cos(BOUND) for every T. No inverse cosine is needed.

What is trusted: Python, `mpmath.iv`, and the short program `certify.py`.

## What kind of result this is

These are new best known coverings: upper bounds on the smallest possible radius. **None is proven
optimal**, and a better arrangement may exist for any of them.

## Where each record started

The certificate does not depend on this section. It is here so that credit is accurate. It comes from
our run log, `runs.tsv` (1,669 runs over N = 51 to 130 except 54), and cannot be checked from the point
sets. In that log the
mode says where a run started: `hop` = random points; `sym` = random points with a symmetry; `hopT` =
the published set for the same N; `hopN` = a published neighbour, seed 22 = the N-1 set plus one
point, seed 23 = the N+1 set minus one point. Seeds 801 to 820 are 240 s runs from
random points, made on 26 December 2026: 801 to 810 cover every N in that range, 811 all but N = 78 to 80,
and 812 to 820 only N = 81 to 130. `flag` is NEW for a run that beat the table and `eq` for
one that matched it. For some N an `eq` run ends about 0.0000001 deg below the table's value; we put that down
to rounding and do not count it as a new set. `difference` is the polished radius minus the table's;
for seeds 801 to 820 the table already included our ten sets of 25 December. `hits` counts how often a
run came within 0.01% of the table's value of 1 - cos(radius), or better; it does not count how often
it reached our set. Runs more than 0.03 deg above the table were not polished, so their two radii are
equal. Six `sym` runs (N = 85, 89, 118, 121, 123, 130) found no usable candidate and show `nan`.

"Runs" counts how many of our separate runs for that N ended at exactly this arrangement's radius (to
0.0000001 deg). **Every one of these sets may be improvable.** We call it **likely** when only one or
two runs reached it.

| N | Runs that reached it started from | Runs that reached it | Likely improvable | Compared with the published set for the same N |
|---|---|---|---|---|
| 65 | random points | 7 of 13 | possible | different arrangement (published: Bouchebaba, 2026) |
| 66 | random points | 12 of 13 | possible | different arrangement (published: Hardin, Sloane and Smith, 1994) |
| 67 | random points | 12 of 13 | possible | different arrangement (published: Bouchebaba, 2026) |
| 83 | first the published N = 83 set (Cohn, 2026); then also the published N = 84 set (Hardin, Sloane and Smith, 1994) minus one point, and random points | 23 of 26 | possible | different arrangement (published: Cohn, 2026) |
| 86 | random points | 6 of 26 | possible | different arrangement (published: Hardin, Sloane and Smith, 1994) |
| 93 | random points | 12 of 26 | possible | different arrangement (published: Altes and Altes, 2026) |
| 94 | random points | 11 of 26 | possible | different arrangement (published: Hardin, Sloane and Smith, 1994) |
| 95 | first the published N = 94 set (Hardin, Sloane and Smith, 1994) plus one point; then also random points | 11 of 26 | possible | different arrangement (published: Altes and Altes, 2026) |
| 100 | random points | 10 of 26 | possible | different arrangement (published: Altes and Altes, 2026) |
| 101 | first the published N = 100 set (Altes and Altes, 2026) plus one point; then also random points | 7 of 26 | possible | different arrangement (published: Hardin, Sloane and Smith, 1994) |
| 104 | published N = 104 set (VerifyHash, 2026); the other 25 runs, from other starts, all ended above the table value | 1 of 26 | yes | **same arrangement**, only polished further; after the best rotation, no point moves more than 0.008 deg |
| 105 | random points | 9 of 26 | possible | different arrangement (published: Hardin, Sloane and Smith, 1994) |
| 115 | random points | 2 of 26 | yes | different arrangement (published: Altes and Altes, 2026) |
| 127 | random points | 14 of 26 | possible | different arrangement (published: Altes and Altes, 2026) |

"Different arrangement" means that the neighbour graphs (Delaunay triangulations) are not the same
under any relabelling, rotation or mirror image. `compare.py` tests this exactly, without any
alignment, once the triangulations are known. Those come from floating-point hulls.

**N = 83.** The first run started from Henry Cohn's file. The result is not a small refinement of
it: after the best alignment we found, half of the points have moved by more than 2.9 deg and one by
about 14 deg, where neighbours are about 24 deg apart, and the number of points with 7 neighbours
falls from 9 to 4. Cohn's set appears to be a local optimum: 129 of its 162 holes are equally
deep, and re-optimising it after small random shifts leads back to the same radius. So the gain comes
from rearranging points, not from polishing. The shared neighbour pairs (at least 232 of 243) say
little about how related the two sets are, because good coverings found independently also share
most pairs: our N = 127 set, found from random points, shares at least 367 of 375 with the published one.

**N = 104.** The gain, 0.0000582 deg, comes only from finishing the numerical optimisation of
VerifyHash's set (https://doi.org/10.5281/zenodo.25500115). The arrangement is theirs, which is why the
file is in `polished/` and not in `points/`.

## Independent checks

- `covlib.py` (verifier 1): double-precision hull; gives the exact covering radius up to rounding.
  It shares no code with the certificate but uses the same method.
- `verify2.py` (verifier 2): uses no hull or triangulation and shares no code with the other two. It samples the
  sphere densely, climbs to the deepest holes, and prints a witness point that really is that far
  from every centre. It is a lower bound, so agreement with the certificate pins the value from both
  sides.
- `controls.py`: on the published sets for 12 values of N the three programs reproduce the table; the
  certificate refuses a radius 0.0000002 degrees below the table's, a damaged triangle list and
  malformed numbers; and all three score a perturbed
  set and a set with one point removed as worse.
