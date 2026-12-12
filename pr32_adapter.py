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

PARAMS = "P.lambda P.delta P.mu P.tau (P.omega * P.Mp)"
BAND = f"ReducedModel.inBand {PARAMS} P.gamma"
SIGNED = f"ReducedModel.signedCondition {PARAMS} P.gamma"
CUTOFF = (f"ReducedModel.Slower.cutoff (ReducedModel.bridgeQ {PARAMS} / "
             f"ReducedModel.bridgeV {PARAMS}) P.gamma")
THRESHOLD = f"{CUTOFF} ≤ P.delta / P.mu"
UNIFORM = f"min (1/(1+P.gamma)) ({CUTOFF}) ≤ P.delta / P.mu"


BOX = (f"ReducedModel.boxCondition (P.delta / P.mu) "
       f"(ReducedModel.bridgeQ {PARAMS} / ReducedModel.bridgeV {PARAMS}) "
       f"(1-1/(1+(P.omega * P.Mp)*ReducedModel.bridgeQ {PARAMS})) P.gamma")


QUARTER = BOX.replace("boxCondition", "quarterCondition")


SQUARE = BOX.replace("boxCondition", "squareCondition").removesuffix(" P.gamma")


WIDE = SQUARE.replace("squareCondition", "wideCondition")


LOG = BOX.replace("boxCondition", "logCondition") + " P.p"


POWER = LOG.replace("logCondition", "powerCondition")
INTERPOLATED = LOG.replace("logCondition", "interpolatedCondition")
ENVELOPE = LOG.replace("logCondition", "envelopeCondition")


def comparison(name, theorem, restriction, *, include_basic=True, args="hc"):
    if include_basic:
        restriction = f"1 ≤ P.p + P.gamma ∨ P.omega * P.Mp = 0 ∨ {restriction}"
    return f"""theorem {name}_statement : ∀ P : Params, P.Legal → 1 < R0 P →
    ({restriction}) → GloballyAsymptoticallyStable P := by
  intro P hlegal hr hc
  obtain ⟨hγ, hl, hδ, hτ, hω, hμ, hM, hp⟩ := hlegal
  have he : endemic P =
      ReducedModel.center P.lambda P.delta P.mu P.tau (P.omega * P.Mp) := by
    unfold endemic Vinf Qinf R0 ReducedModel.center ReducedModel.bridgeV ReducedModel.bridgeQ
    rw [mul_assoc P.lambda P.omega P.Mp, mul_assoc P.delta P.omega P.Mp]
  have result := ReducedModel.{theorem} hl hδ hμ hτ (mul_nonneg hω hM) hγ hp hr {args}
  rw [← he] at result
  exact result

#check {name}_statement
#print axioms {name}_statement
"""


PROOF = "\n".join([
    comparison("restricted", "stability", "P.delta = P.mu"),
    comparison("band", "stability_band", BAND),
    comparison("filter", "stability_filter", f"P.mu ≤ P.delta ∨ {BAND}"),
    comparison("signed", "stability_signed", f"P.mu ≤ P.delta ∨ {BAND} ∨ {SIGNED}"),
    comparison("threshold", "stability_threshold", THRESHOLD),
    comparison("uniform", "stability_uniform", UNIFORM),
    comparison("box", "stability_box", f"{UNIFORM} ∨ {BOX}"),
    f"""theorem family_statement : ∀ P : Params, P.Legal → 1 < R0 P →
    ∀ u : ℝ, 0 < u → u ≤ 1/2 → u ≤ P.delta / P.mu → 1-u ≤ P.gamma →
      1-1/(1+(P.omega * P.Mp)*ReducedModel.bridgeQ {PARAMS}) ≤ 2*u^2/3 →
      GloballyAsymptoticallyStable P := by
  intro P hlegal hr u hu hu' ha hg hb
  obtain ⟨hγ, hl, hδ, hτ, hω, hμ, hM, hp⟩ := hlegal
  have he : endemic P =
      ReducedModel.center P.lambda P.delta P.mu P.tau (P.omega * P.Mp) := by
    unfold endemic Vinf Qinf R0 ReducedModel.center ReducedModel.bridgeV ReducedModel.bridgeQ
    rw [mul_assoc P.lambda P.omega P.Mp, mul_assoc P.delta P.omega P.Mp]
  have result := ReducedModel.stability_family hl hδ hμ hτ (mul_nonneg hω hM) hγ hp hr hu hu' ha hg hb
  rw [← he] at result
  exact result

#check family_statement
#print axioms family_statement
""",
    comparison("quarter", "stability_quarter", f"{UNIFORM} ∨ {BOX} ∨ {QUARTER}"),
    comparison("square", "stability_square", f"{UNIFORM} ∨ {BOX} ∨ {QUARTER} ∨ {SQUARE}"),
    comparison("wide", "stability_wide", f"{UNIFORM} ∨ {BOX} ∨ {QUARTER} ∨ {SQUARE} ∨ {WIDE}"),
    comparison("log", "stability_log", f"{UNIFORM} ∨ {BOX} ∨ {QUARTER} ∨ {SQUARE} ∨ {WIDE} ∨ {LOG}"),
    comparison("log_threshold", "stability_log_threshold",
               "R0 P ≤ 1+min (P.delta/P.mu) P.gamma", include_basic=False),
    comparison("log_weighted", "stability_log_weighted",
               "(1-P.delta/P.mu)*(R0 P-1) ≤ P.delta/P.mu ∧ (1-P.p)*(R0 P-1) ≤ P.gamma",
               include_basic=False, args="hc.1 hc.2"),
    comparison("power", "stability_power",
               f"{UNIFORM} ∨ {BOX} ∨ {QUARTER} ∨ {SQUARE} ∨ {WIDE} ∨ {LOG} ∨ {POWER}"),
    comparison("power_threshold", "stability_power_threshold",
               "(1-min (P.delta/P.mu) P.gamma)*R0 P ≤ 1", include_basic=False),
    comparison("interpolated", "stability_interpolated", INTERPOLATED, include_basic=False),
    comparison("envelope", "stability_envelope",
               f"{UNIFORM} ∨ {BOX} ∨ {QUARTER} ∨ {SQUARE} ∨ {WIDE} ∨ {LOG} ∨ {POWER} ∨ {ENVELOPE}"),
    "end Bio.prion_general_incidence_global_stability\n",
])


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
    output = "import PowerGlobal\n\n" + definitions + PROOF
    sys.stdout.buffer.write(output.encode("utf-8"))


if __name__ == "__main__":
    main()
