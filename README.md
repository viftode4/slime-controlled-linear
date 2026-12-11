# Exact Toffoli minimum for a controlled invertible GF(2)-linear map

Task: given an invertible n×n matrix L over GF(2) and a flag b, implement |b>|x> -> |b>|L^b x> with X, CNOT and Toffoli gates and no extra wires.

**Claim (ours).** The minimum number of Toffolis is exactly rank(L−I). The construction in `compiler/controlled_linear.py` reaches it.
Lower bound: modulo affine functions, X and CNOT cannot enlarge the span of the wire functions and each Toffoli enlarges it by at most one dimension; the target output contains b·(L−I)x, which gives rank(L−I) independent nonlinear forms.
For a linear involution with k independent flags, XOR the flags into one and run one controlled block: rank(L−I) Toffolis in total.

**Prior work.** [arXiv 2512.24982](https://arxiv.org/abs/2512.24982) gives a construction with n−c Toffolis (c = number of Jordan blocks (x+1)^d) and shows it is within a factor 3/2 of optimal. For invertible L, n−c = rank(L−I), so the count is the same; we add the matching lower bound and the multi-flag fusion.

**Checks (run them).**
- `python3 check.py`: 803 random invertible L, n=1..8: every circuit is correct on all inputs and its Toffoli count equals rank(L−I).
- `python3 exhaustive_n2.py`: breadth-first search over all 40,320 permutations of 3 wires: exact minimum for all 6 controlled 2×2 maps equals rank(L−I). The 3-bit case (4 wires, 16! permutations) was not searched.

Example: multiplication by x+1 modulo x^8+x^4+x^3+x+1: 8 Toffolis (24 CNOTs) versus 9 Toffolis for a PLU construction. Whether this helps depends on the price of a Toffoli against CNOTs.

Made by SLIME
