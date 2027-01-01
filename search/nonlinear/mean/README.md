# Average of links and squares: programs of [DRAFT-4](../DRAFT-4.md)

Draft, read by nobody else so far; nothing in the main repository depends on it.

    gcc -O2 -o response response.c
    ./run_all.sh 3000 4 OUT                                  # about 12 minutes on two cores; the stored result is responses/
    python3 -B constants.py PATH_OF_THE_4D_REPOSITORY > constants.txt
    python3 -I -B average.py constants.txt responses         # output: EXPECTED-average.txt
    python3 -B test_average.py constants.txt responses       # 12 damaged versions are refused

`response.c`, `constants.py` and `average.py` use whole numbers only. `unit.py`, `endtoend.py`, `words.py` are floating-point tests, and `exploration/` holds the floating-point search; neither is evidence.
