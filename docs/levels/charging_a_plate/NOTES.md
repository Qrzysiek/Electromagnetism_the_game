# Charging a plate: notes for the owner

- **The design comment's solving interval is a coarse scan's.** `scripts/designs/matter.py`
  (`charging_a_plate`) says the supply solves "from -140k to -85k (generator window)". The
  interval is −143.2k to −81.0k: this document's continuum edges (`eq:window`, −143217 ± 7 and
  −81030 ± 4), and the game agrees at 500 V steps:
  `generator window levels/49_charging_a_plate.json --element 1 --from -83000 --to -79000 --steps 8`
  solves down to −81.5k and not at −81.0k; `--from -145000 --to -141000` solves at −143.0k and not
  at −143.5k. The comment's numbers come from the default scan (240 steps over ±310k, 2.6k apart).
  Not changed here (outside a document's scope); the rest of the comment (τ = 7.9, −120k at 12.49,
  −60k at 11.22, C = 2.63) matches the document.
