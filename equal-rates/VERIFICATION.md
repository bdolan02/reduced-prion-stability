# Checking the equal-rate theorem

The [proof](PROOF.md) treats the autonomous limiting equations with $R_0>1$, $p=0$, $a=b>0$, $0\le\beta\le1/2$ and $0<\gamma\le b/4$. It uses no empirical parameter grid. The arithmetic below supports the written derivation.

## Replay

From this directory, with Python 3 and assertions enabled, run

~~~sh
python3 -I -B verify.py
~~~

Only the Python standard library is required. The runner checks the two transcripts byte for byte. From a clean checkout, the file digests can also be checked with `shasum -a 256 -c SHA256SUMS` in this directory.

* [identities.py](identities.py) expands 16 identities in rational polynomials. These include the characteristic polynomial, zero saturation, the integral kernel, the scaled derivative in (4), and the two large-rate arguments. For (4) it differentiates $r$ directly with the vector field multiplied by $D$, uses $Q=q/c$ as a symbol and multiplies both sides by $b^2D$. The diagonal prescription for $W_v$ and the fundamental theorem of calculus are analytical inputs. [Expected output](identities.txt).
* [bounds.py](bounds.py) uses fractions for the budget in each sign case. It bounds positive exponentials by a Taylor sum through degree 12 with the tail bounded by its first term times $1/(1-t/14)$. The script checks the numerical comparisons after the reductions in the text. [Expected output](bounds.txt).

The coefficient of $KT$ in the lower bound is at least $1/10$ for $u\le v$, $7/20$ for $v<u\le0$, and $1/20$ for $v<u$ and $u>0$. The coefficient of $G^2$ is at least $7/20$ throughout. No bound divides by $T$ or $G^2$. At $b=3/20$ both the shifted energy and the argument in Section 6.1 apply. The filter in Section 6.2 includes $b=1$. Section 2 handles $\beta=0$ separately.

## Review and limitations

Two other AI agents reviewed the small-rate estimates. One also checked the full proof, including the large-rate argument and the endpoints. An earlier version of the algebra script omitted a factor of $b$ when clearing the kinetic energy denominator. The resulting mismatch was corrected in the script. The proof did not change.

The scripts test algebra and scalar bounds. The choice of inequalities, the local stability and compactness arguments, and the inference from the limit set are mathematical arguments for review. There has been no independent human review or Lean certification of this theorem. The unrestricted [Left to Solve problem](https://lefttosolve.com/biology/p/prion-general-incidence-global-stability) remains open. This result concerns only the autonomous ODE.
