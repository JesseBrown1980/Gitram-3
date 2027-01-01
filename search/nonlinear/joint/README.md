# Programs of Draft 5

| File | What it does |
|---|---|
| `joint142.py`, `own142.py` | averages with moved walls, all links and squares at once, the set `K` (sections 3, 4, 8); two programs without shared code |
| `decay142.py`, `owndecay142.py` | floors where links are at most 1/820, rate of decay (sections 6, 7); two programs without shared code |
| `test_joint.py` | runs all four, compares with `EXPECTED-*.txt`, compares the two chains, tries 29 damaged copies |
| `exploration/` | floating point, not evidence: first estimate of the rate, true decay and true cost of the weights at the flat field |

They need a copy of the [main repository](https://github.com/JesseBrown1980/yang-mills-4-dimensional-continum-proof) with Reviews 140 and 141:

    python3 -I -B joint142.py PATH_OF_THE_MAIN_REPOSITORY
    python3 -B test_joint.py PATH_OF_THE_MAIN_REPOSITORY      # about three and a half minutes
