# The Willow comparison, tested with Google's two measures

29 December 2026. Engine: `src/main.rs` of [Asolaria-12.5-B-full-power-vrs-Willow-Chip](https://github.com/JesseBrown1980/Asolaria-12.5-B-full-power-vrs-Willow-Chip), its functions unchanged; only an entry point was added so that it reads and prints data. [Prediction](PREDICTION.txt) written before the run. [Results](RESULTS-20261229.txt).

1. **Circuit sampling** (`rcs.py`): 12 qubits on a 3×4 grid, 40 cycles, random √X, √Y, √W and iSWAP-like gates, linear cross-entropy score. A perfect sampler gets 1.00, coin flips 0.00, the engine 0.00 for three ways to read bits from its numbers. The engine has no input for a circuit: it does the same steps whatever the gates are.
2. **Error correction** (`qec.py`): rotated surface code, bit flips, perfect measurement, which is easier than the real experiment. Standard matching repairs 94 to 99.7 percent of the rounds with errors at 3 percent noise, better with size. The engine returns its input every time and repairs nothing; its own test compares input and output and so reports 100 percent.
3. **The 24-qubit result stands.** Google's `circuit_q24` was run again from the QNN repository on another machine: the receipt is identical byte for byte.

**Not run:** the real 103-qubit circuit. No ordinary computer can.
