# Average of links and squares: programs of [DRAFT-4](../DRAFT-4.md)

Draft, read and repaired on 1 January 2027; the repaired programs are `tests/review141/` of the main repository. These are the earlier versions; see the status line of the draft.

    gcc -O2 -o response response.c
    ./run_all.sh 3000 4 OUT                                  # about 12 minutes on two cores; the stored result is responses/
    python3 -B constants.py PATH_OF_THE_4D_REPOSITORY > constants.txt
    python3 -I -B average.py constants.txt responses         # output: EXPECTED-average.txt
    python3 -B test_average.py constants.txt responses       # 12 damaged versions are refused

`response.c`, `constants.py` and `average.py` use whole numbers only. `unit.py`, `endtoend.py`, `words.py` are floating-point tests, and `exploration/` holds the floating-point search; neither is evidence.

Second program (`own/`, no shared code; takes only the witness):

    gcc -O2 -o own/own_sums own/own_sums.c
    python3 -B own/own_tables.py PATH_OF_THE_4D_REPOSITORY TABLES
    own/run_own.sh 3000 4 TABLES OUT_1 OUT_2                  # witnesses are deleted after use; the stored result is own/sums/
    python3 -I -B own/own_average.py TABLES own/sums          # output: own/EXPECTED-own_average.txt
    python3 -B own/compare.py responses/c3.txt own/sums/c3.txt

## In 3D

![The response of the lattice to a push on one link, turning](../view3d/push-turning.gif)

The field `w₀` for a link of kind `c3`, from `response 3000 3 c3`. Interactive page: [view3d/index.html](../view3d/index.html) (download and open in a browser). More pictures are in the [README of the branch](../../../README.md).
