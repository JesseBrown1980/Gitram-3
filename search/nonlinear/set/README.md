# Programs for DRAFT-3 (31 December 2026)

Whole numbers only. **Unread draft; nothing here is registered.** Table: `../../angle_search/passed/table_s72_room1120.txt.gz` (sha256 of the text `ebe8e150…03e1`).

| | First program | Second program, no shared code |
|---|---|---|
| Constants of single links and squares in a window | `kappa.py`, on the matrix of the first window program (`window139.py` with room 28/25) | `own_kappa.py`, on the matrix of the second one (`recon139.py` with room 28/25), with an approximate inverse and an exact residual |
| The set at `β = 9⁷` | `check_set.py`, output `EXPECTED-check_set-s72.txt` | `own_set.py`, output `EXPECTED-own_set-s72.txt` |
| Damaged copies | `damage_set.py`: 21 of 21 noticed | `damage_own.py`: 27 of 27 noticed, all by the stored output |

Both chains end with the same result: links need 0.005856 and 0.005855 of 1/170 = 0.005882, squares 0.005608 of 1/177 = 0.005649. The 945 constants of the window agree to 0.013 per cent.
With the newer table `table_s72_room0960.txt.gz` (rooms 24/25 in both window programs; budgets 600 300; settings `72 960 480 173 174 1000 80 4782969`) links need 0.005626 of 0.005780 and squares 0.005509 of 0.005747: outputs `EXPECTED-*-s72r960.txt`.
The second program was written by the author of the first one, from the same formulas of the draft. It finds slips in the programs, not errors in the draft.

    python3 -I -B kappa.py     WINDOW TABLE 72 600 300 > kappa.txt      python3 -I -B check_set.py kappa.txt 72 1120 480 170 177 950 75 4782969
    python3 -I -B own_kappa.py RECON  TABLE 72 600 300 > own.txt        python3 -I -B own_set.py   own.txt   72 1120 480 170 177 950 75 4782969
