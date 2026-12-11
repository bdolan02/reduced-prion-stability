"""Emit a local Lean comparison with theopavlove's proposal, from the exact source.

    python3 -I -B pr32_adapter.py proposal.lean > Comparison.lean

With no argument the source is read from standard input. The input is the raw file
Statements/prion-general-incidence-global-stability.lean at commit
a96234015b014d156d15c82b1c70e53bd811cbd9 of theopavlove/left-to-solve-biology,
Git blob 726f9ea33e04ced6cc114974267772e5054acfc8.
See https://github.com/lefttosolve-bio/left-to-solve-biology/pull/32
"""

import argparse
import hashlib
import re
import sys


SOURCE_SIZE = 7907
SOURCE_SHA256 = "a868c7f1649c1b22be658f62c4cf0e944f9c8d1ecbb501cdd8fbe11b90c933da"

PROOF = """theorem restricted_statement : ∀ P : Params, P.Legal → 1 < R0 P →
    (1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨ P.delta = P.mu) → GloballyAsymptoticallyStable P := by
  intro P hlegal hr hc
  obtain ⟨hγ, hl, hδ, hτ, hω, hμ, hM, hp⟩ := hlegal
  have he : endemic P =
      ReducedModel.center P.lambda P.delta P.mu P.tau (P.omega * P.Mp) := by
    unfold endemic Vinf Qinf R0 ReducedModel.center ReducedModel.bridgeV ReducedModel.bridgeQ
    rw [mul_assoc P.lambda P.omega P.Mp, mul_assoc P.delta P.omega P.Mp]
  have result := ReducedModel.stability hl hδ hμ hτ (mul_nonneg hω hM) hγ hp hr hc
  rw [← he] at result
  exact result

#check restricted_statement
#print axioms restricted_statement

theorem band_statement : ∀ P : Params, P.Legal → 1 < R0 P →
    (1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨
      ReducedModel.inBand P.lambda P.delta P.mu P.tau (P.omega * P.Mp) P.gamma) → GloballyAsymptoticallyStable P := by
  intro P hlegal hr hc
  obtain ⟨hγ, hl, hδ, hτ, hω, hμ, hM, hp⟩ := hlegal
  have he : endemic P =
      ReducedModel.center P.lambda P.delta P.mu P.tau (P.omega * P.Mp) := by
    unfold endemic Vinf Qinf R0 ReducedModel.center ReducedModel.bridgeV ReducedModel.bridgeQ
    rw [mul_assoc P.lambda P.omega P.Mp, mul_assoc P.delta P.omega P.Mp]
  have result := ReducedModel.stability_band hl hδ hμ hτ (mul_nonneg hω hM) hγ hp hr hc
  rw [← he] at result
  exact result

#check band_statement
#print axioms band_statement

theorem filter_statement : ∀ P : Params, P.Legal → 1 < R0 P →
    (1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨ P.mu ≤ P.delta ∨
      ReducedModel.inBand P.lambda P.delta P.mu P.tau (P.omega * P.Mp) P.gamma) → GloballyAsymptoticallyStable P := by
  intro P hlegal hr hc
  obtain ⟨hγ, hl, hδ, hτ, hω, hμ, hM, hp⟩ := hlegal
  have he : endemic P =
      ReducedModel.center P.lambda P.delta P.mu P.tau (P.omega * P.Mp) := by
    unfold endemic Vinf Qinf R0 ReducedModel.center ReducedModel.bridgeV ReducedModel.bridgeQ
    rw [mul_assoc P.lambda P.omega P.Mp, mul_assoc P.delta P.omega P.Mp]
  have result := ReducedModel.stability_filter hl hδ hμ hτ (mul_nonneg hω hM) hγ hp hr hc
  rw [← he] at result
  exact result

#check filter_statement
#print axioms filter_statement
end Bio.prion_general_incidence_global_stability
"""


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=argparse.FileType("rb"), nargs="?",
                        default=sys.stdin.buffer)
    args = parser.parse_args()
    data = args.source.read(SOURCE_SIZE + 1)
    if len(data) != SOURCE_SIZE or hashlib.sha256(data).hexdigest() != SOURCE_SHA256:
        parser.error("expected the exact UTF-8 source from proposal 32, with LF endings")

    source = data.decode("utf-8")
    start = source.index("namespace Bio.prion_general_incidence_global_stability")
    stop = source.index("/-- **The statement.**", start)
    # The pinned declaration block has only non-nested documentation comments.
    definitions = re.sub(r"/--.*?-/\n", "", source[start:stop], flags=re.DOTALL)
    output = "import FilterGlobal\n\n" + definitions + PROOF
    sys.stdout.buffer.write(output.encode("utf-8"))


if __name__ == "__main__":
    main()
