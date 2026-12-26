# Sphere coverings

Point sets that cover the sphere with N equal caps, with a smaller cap radius than the best known values we could find. They improve entries in the table "Coverings by N spherical caps in 3 dimensions" that [Henry Cohn maintains](https://cohn.mit.edu/sloane/).

**The list to read is [`coverings.csv`](coverings.csv).** It has one row per set: N, the radius in degrees (rounded up to 7 decimals, as in the table), the file, who to credit, and the value it improved on.

## New arrangements

| N | Previous radius | New radius | Previous credit |
|---|---|---|---|
| 66 | 15.9550615 | 15.9535855 | Hardin, Sloane and Smith, 1994 |
| 67 | 15.8547005 | 15.8529825 | Sami Bouchebaba, 2026 |
| 83 | 14.2082603 | 14.2055218 | Henry Cohn, 2026 |
| 86 | 13.9626271 | 13.9620243 | Hardin, Sloane and Smith, 1994 |
| 93 | 13.4243544 | 13.4149834 | Steve Altes and Remy Altes, 2026 |
| 95 | 13.2835370 | 13.2809024 | Steve Altes and Remy Altes, 2026 |
| 101 | 12.8693268 | 12.8650654 | Hardin, Sloane and Smith, 1994 |
| 105 | 12.6206479 | 12.6187815 | Hardin, Sloane and Smith, 1994 |
| 127 | 11.4535068 | 11.4532869 | Steve Altes and Remy Altes, 2026 |

"Previous" means the table on 25 December 2026. In all nine, the neighbour graph differs from that of the previous set.

Three of the nine were first reached from other people's published sets, and later from random points too: N = 83 from Henry Cohn's N = 83 set, N = 95 from the 1994 N = 94 set plus one point, and N = 101 from Steve and Remy Altes's N = 100 set plus one point. [METHOD.md](METHOD.md) says where every set came from and how many runs reached it.

## N = 104 is VerifyHash's arrangement

[`polished/cov3-104.txt`](polished/cov3-104.txt) lowers the radius for N = 104 from 12.6617299 to 12.6616717. **The arrangement is [VerifyHash's](https://doi.org/10.5281/zenodo.25500115).** We only finished the numerical optimisation: after the best rotation, no point moves by more than 0.008 degrees and the neighbour graph is the same. Please credit VerifyHash for this one.

## Format

One point per line, as `x,y,z`. Divide each point by its length to put it on the unit sphere. Each radius holds for exactly the decimals in the file.

## Check it yourself

```sh
pip install numpy scipy mpmath
python3 check_all.py
```

For every row this does three things:

1. `code/certify.py` proves, with outward-rounded interval arithmetic, that the caps cover the sphere at the stated radius.
2. The same program must refuse the radius when it is lowered by 0.0000001 degrees.
3. `code/verify2.py`, which uses no triangulation and shares no code with the first, must find the same radius.

[METHOD.md](METHOD.md) has the proof behind the certificate.

## How they were found

`code/covsearch.cpp` runs basin hopping on the largest circumradius of the Delaunay triangles. `code/polish.py` then finishes the best candidates with a sequence of linear programs. [`runs.tsv`](runs.tsv) logs all 353 runs, including the ones that found nothing.

## What is not claimed

These are upper bounds. None of the sets is proven to be the best possible, and most were reached by only one or two runs, so they can probably be improved.

## Credit

Arun Kishore Ramakrishnan (Independent), 2026. The programs were written and the search was run by an AI assistant (Claude) under my direction.

MIT license.
