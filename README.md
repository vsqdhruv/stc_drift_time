# STC

## Files
- `onetrack_fitter.cpp`  fits the single track in onetrack.raw
- `manytrack_fitter.cpp` fits every event in manytracks.raw, writes one line per event to fits.txt
- `explore.C`            ROOT: pre-selection cut distributions, used to choose the selections
- `analyse.C`            ROOT: applies selections, gives results with statistical errors
- `Makefile`
- `plots/`, `results.txt`, `onetrack_result.txt`  outputs

## Run
Put .raw files into directory, then
```
make run
```
(`make` builds binaries only, `clean` removes binaries and fits.txt, `make reset` removes all outputs)

## Method
- We unpack each 16-bit hit. Information is : layer = bits 0-2, wire = bits 3-5, TDC count = bits 6-15. Wire at $x_i = \text{layer}$, $y_i = \text{wire} + 0.5$ for odd layers (cm). Events are streamed one at a time.
- Drift time can be derived via TDC count. A TDC count of $n$ means $t \in [n, n+1) \times 0.5~\text{ns}$. Our analysis leads us to choose the bin centre as point of reference, such that drift time is calculated as $t_i = (n_i + 0.5) \times 0.5~\text{ns}$.
- The particle track can be parameterised as $$x\sin\theta - y\cos\theta + b = 0.$$ For a hit at a wire $i$, the distance to the particle track can be expressed as $$s_i(x_i\sin\theta - y_i\cos\theta + b) = v t_i,$$ with $s_i = \pm1$ the side of the wire.
- Dividing both sides through by $v$ and $s_i$ gives a linear model $$T_i = s_i t_i = A x_i - B y_i + C,$$ with $A = \sin\theta/v$, $B = \cos\theta/v$, $C = b/v$.
- This is just a matrix equation! Form: $$\vec{T}=\textbf{M}\vec{u}$$ $\textbf{M}$ has dimensions $(3\times 8)$ with rows $M_i$ = $(x_i, -y_i, 1)$. $\vec{u} = (A, B, C)^T$ contains our unknown parameters, and $\vec{T}$ contains our signed wire hit times.
- For each of the 128 sign patterns ($s_0 = +1$ removes the global flip), we solve a modified version of this equation. $\textbf{M}$ is not invertible hence we multiply the system by $\textbf{M}^T$ and solve that system. This follows as: $$u = (A, B, C)^T = N^{-1}q$$ $$N = M^TM, \quad q = M^TT.$$ We solve this for each of the 128 sign combinations (we hard set $s_0 = +1$ to remove global flips scenario). $N^{-1}$ is a hand-coded $3\times3$ inverse matrix, computed once per event. 
- We also compute the squared sum residual of our fit parameters $R = \sum_i t_i^2 - q\cdot u$. The lowest and next-lowest residual are stored for ambiguity cut analysis.
- A pattern is rejected unless every drift distance $v t_i \le 0.5$ cm. Hits with TDC $= 0$ have their sign fixed (both signs give the same fit). Then $v = 1/\sqrt{A^2 + B^2}$, $\theta = \mathrm{atan2}(A, B)$, $b = Cv$.
