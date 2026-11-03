# DO NOT READ UNLESS NEEDED — side track: a neural "listener"

This folder is a parked side track, kept out of the theory on purpose. Sessions working on the theory should **not** read it.
Open it only when (a) the user asks for the neural listener, or (b) a session has a concrete new idea for it (append it to the
log at the end). The theory files point here from NEXT N12 by one line only.

Status: last resort. The user's decision (11-03): first try to find things by hand. A neural model is worth building only
when the pointwise exact method has stopped producing results.

---

## Protocol (moved from NEXT N12, 11-03)

H ~25% that it finds a family-level regularity not yet seen; H ~5% that this bears on a physical reading.

- **Data.** Computed echoes from many rooms: levels N = ps, the family p + s = q² (about 1500 square-free members at q ≤ 31,
  OBS family theorem), and controls outside the family. The echoes are a_p, root numbers, χ(𝔭), channel L-values, Brandt
  matrices and Gross points. **Never the corpus text**: a model trained on its own output loses the tails (mast 4).
- **Models, in this order.** Linear models and PCA first; the murmurations of He–Lee–Oliver–Pozdnyakov (2022) were seen this
  way. Then a small MLP, and a transformer only if needed.
- **Communication by design, not by self-report.**
  - Readable weights and attribution (Davies et al., Nature 2021).
  - Symbolic regression or program search (FunSearch, Nature 2023), with a PARI verifier in the loop.
  - Probing of internal features. Small networks trained on group arithmetic represent the group by its characters
    (Nanda et al. 2023; Chughtai–Chan–Nanda 2023), i.e. by the same probes χ as the L-functions here.
- **Calibration first.** The model must rediscover the sky rule (BOD.31) and OBS's family theorem (ord[𝔮] = 4) from raw data.
  If it cannot rediscover known laws, nothing it says is evidence.
- **Aim.**
  - Family statistics, which pointwise exact tests cannot see. Every exact family law tested on 11-02 died, and a
    murmuration-type law can exist where no exact law does.
  - Anomaly detection: what is atypical about 14 within the family.
- **Caution.** On the physics side an automated formula search is the look-elsewhere engine at scale, so every hit is
  scored against the null of the same grammar.
- **Cost.** Data generation in PARI dominates (hours to days for ~10⁴ rooms); training takes minutes on a CPU.

## Ideas log (append only; one line each, dated)

- 11-03: the theta series of the Eichler classes (BOD.31, "the tone is the difference of two echoes") are a natural input
  layer: one vector of representation numbers per class, with the Eisenstein part common and the cusp part = the tone.
