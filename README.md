# STC drift-time relation investigation

## Files
- `onetrack_fitter.cpp`  fits the single track in onetrack.raw
- `manytrack_fitter.cpp` fits every event in manytracks.raw, writes one line per event to fits.txt
- `explore.C`            ROOT: pre-selection cut distributions, used to choose the selections
- `analyse.C`            ROOT: applies selections, gives results with statistical errors
- `Makefile`
- `plots/`, `results.txt`, `onetrack_result.txt`  outputs

## Run
With .raw files in directory, run
```
make run
```
`make run`:
1. compiles both fitters if not built already
2. runs `onetrack_fitter`, prints result, and saves it to `onetrack_result.txt`
3. runs and times `manytrack_fitter`, writing to `fits.txt`
4. runs `explore.C`: pre-selection plots (`plots/explore.png`) and per-threshold counts to choose selection thresholds
5. runs `analyse.C`: applies selections, writes to `results.txt` and `plots/results.png`

`make` compiles binaries only, `make clean` removes binaries and fit results, `make reset` removes all outputs.

## Method
- We unpack each 16-bit hit. Information is : layer = bits 0-2, wire = bits 3-5, TDC count = bits 6-15. Wire at $x_i = \text{layer}$, $y_i = \text{wire} + 0.5$ for odd layers (cm). Events are streamed one at a time.
- Drift time can be derived via TDC count. A TDC count of $n$ means $t \in [n, n+1) \times 0.5~\text{ns}$. Our analysis leads us to choose the bin centre as point of reference, such that drift time is calculated as $t_i = (n_i + 0.5) \times 0.5~\text{ns}$.
- The particle track can be parameterised as $$x\sin\theta - y\cos\theta + b = 0.$$ For a hit at a wire $i$, the distance to the particle track can be expressed as $$s_i(x_i\sin\theta - y_i\cos\theta + b) = v t_i,$$ with $s_i = \pm1$ the side of the wire.
- Dividing both sides through by $v$ and $s_i$ gives a linear model $$T_i = s_i t_i = A x_i - B y_i + C,$$ with $A = \sin\theta/v$, $B = \cos\theta/v$, $C = b/v$.
- This is just a matrix equation! Form: $$\vec{T}=\textbf{M}\vec{u}$$ $\textbf{M}$ has dimensions $(3\times 8)$ with rows $M_i$ = $(x_i, -y_i, 1)$. $\vec{u} = (A, B, C)^T$ contains our unknown parameters, and $\vec{T}$ contains our signed wire hit times.
- For each of the 128 sign patterns ($s_0 = +1$ removes the global flip), we solve a modified version of this equation. $\textbf{M}$ is not invertible hence we multiply the system by $\textbf{M}^T$ and solve that system. This follows as: $$u = (A, B, C)^T = N^{-1}q$$ $$N = M^TM, \quad q = M^TT.$$ We solve this for each of the 128 sign combinations (we hard set $s_0 = +1$ to remove global flips scenario). $N^{-1}$ is a hand-coded $3\times3$ inverse matrix, computed once per event. 
- We also compute the squared sum residual of our fit parameters $R = \sum_i t_i^2 - q\cdot u$. The lowest and next-lowest residual are stored for ambiguity cut analysis.
- A pattern is rejected unless every drift distance $v t_i \le 0.5$ cm. Hits with TDC $= 0$ have their sign fixed (both signs give the same fit). Then we compute our parameters $$v = 1/\sqrt{A^2 + B^2}, \quad \theta = \texttt{atan2(A, B)}, \quad b = Cv.$$

## Event selection
| reason | cut | rejected |
|---|---|---|
| no pattern passes the drift-distance check | fitter | 291 |
| bad fit | $R_{best} \geq 0.8 ~\text{ns}^2$ | 75 |
| ambiguous | $R_{next} - R_{best} \leq 0.1 ~\text{ns}^2$ | 0 |
| total | | 366 / 1,000,000 (0.04%) |
 
Thresholds chosen from `plots/explore.png`. No event has $R_{next} - R_{best}$ below $\sim 0.35 ~\text{ns}^2$, so the ambiguity cut removes nothing.

## Time offset
Comparing t = 0.5 n (offset 0) with t = 0.5 n + 0.25 ns (bin centre):
 
| | $\texttt{offset 0}$ | $\texttt{offset 0.25}$ |
|---|---|---|
| no plausible fit | 4616 | 291 |
| mean R_best (all fitted events) | 0.460 $\text{ns}^2$ | 0.117 $\text{ns}^2$ |
| $R_{best} \geq 0.8 \text{ns}^2$ | 1927 | 75 | 
| ambiguous  $R_{next} - R_{best} \leq 0.1 ~\text{ns}^2$ | 72 | 0 | 
| mean $v$ | 49.51 $\mu\text{m/ns}$ | 49.30 $\mu\text{m/ns}$ | 
| onetrack $v$ | 53.80 $\mu\text{m/ns}$ | 53.51 $\mu\text{m/ns}$ | 
 
With the bin-centre convention, far fewer events fail the fit or selection cuts. Mean drift velocity shifts 0.4%, onetrack drift velocity shifts from 53.80 to 53.51 um/ns -- this is minimal. Hence we use an offset of 0.25 $\text{ns}$

## Results
`onetrack.raw`: $v = 53.51\ \mu\text{m/ns}$, $\theta = -3.19^\circ$.
 
`manytracks.raw` (999,634 events after cuts):
 
| quantity | value |
|---|---|
| mean drift velocity | $49.30022 \pm 0.00005\ \mu\text{m/ns}$ |
| mean beam angle | $1.667 \pm 0.0030^\circ$ |
| beam angle spread ($1\sigma$) | $2.905 \pm 0.0022^\circ$ |
 
- $v$: histogram mean, error $\mathrm{RMS}/\sqrt{N}$. No Gaussian fit: the $v$ distribution is comb-like (discrete TDC values).
- $\theta$: Gaussian fit within bounds $\mu \pm 2.5\sigma$.
- Per-track angle resolution ($\sim 0.006^\circ$) is negligible, so the fitted $\sigma$ is the beam spread.
- Errors are statistical only.
 
Runtime: $2.7\ \text{s}$ for $10^6$ events.

## AI assistance
Claude (Anthropic) was used for checking, debugging, and assistance with Makefile and ROOT macros.
