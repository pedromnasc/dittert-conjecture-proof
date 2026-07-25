# Attribution and provenance

This directory is an independent reconstruction and audit of the dimension-six
and dimension-seven argument first made public by Hongyuan Lu in July 2026.
It is not presented as an unrelated independent discovery.

## Primary source being reconstructed

- Hongyuan Lu, *Dittert's Conjecture in Dimensions Six through Fifteen: An
  Exact Computer-Assisted Proof*, revision 2.0, 25 July 2026.
- Public source repository:
  <https://github.com/lueluelue2006/dittert-n7-extension>
- Source commit pinned for this reconstruction:
  `56397b70299278b338a286b90361180833dbf983`
- Author ORCID as supplied by the source:
  <https://orcid.org/0009-0008-9446-9016>
- Accessed: 25 July 2026.

The public trail that led to that source consists of two posts by the same
author in this repository:

- [`#14`, “n=7”](https://github.com/pedromnasc/dittert-conjecture-proof/issues/14),
  posted 24 July 2026 with an earlier `n=7`--`15` submission archive; and
- [`#16`, “n=6”](https://github.com/pedromnasc/dittert-conjecture-proof/issues/16),
  posted 24 July 2026 with a pre-audit `n=6`--`15` manuscript PDF.

Those issue attachments are recorded for discovery provenance only. They are
not the version reconstructed here. The mathematical and computational source
for this package is the immutable repository commit above, which incorporates
the author's later audit resolution and corrected submission materials.

The source manuscript is distributed under CC BY 4.0 and its accompanying
software under the MIT License. Those notices are recorded in
[`LICENSE-MANUSCRIPT`](https://github.com/lueluelue2006/dittert-n7-extension/blob/56397b70299278b338a286b90361180833dbf983/MAIN_dittert_6_15/LICENSE-MANUSCRIPT)
and
[`LICENSE-CODE`](https://github.com/lueluelue2006/dittert-n7-extension/blob/56397b70299278b338a286b90361180833dbf983/MAIN_dittert_6_15/LICENSE-CODE)
at the pinned commit.

## What is retained from the source

The reconstruction follows Lu's analytic architecture:

1. Hall-deficit dilation to a doubly stochastic minorant with a forced zero
   block;
2. stable-polynomial capacity and complement-entropy permanent bounds;
3. the single-bridge stationarity/entropy argument for dimension seven;
4. the core-marginal stationarity and two-level extremal reduction for
   dimension six; and
5. exact rational Bernstein certificates for the resulting finite
   polynomial families.

These ideas, the dimension-specific constants, and the finite case families
must be attributed to Lu's manuscript.

## New work in this directory

The files here are written for this repository and are intended to provide:

- a shorter proof note focused only on dimensions six and seven;
- an independently implemented exact-arithmetic reconstruction of every
  finite certificate used for those dimensions;
- explicit formula-to-code maps and case-completeness checks;
- tests designed to reject altered constants, omitted cases, disabled checks,
  and optimized-mode differences; and
- a reproducible audit record that separates machine-checked algebra from the
  human analytic reductions.

Any future publication or redistribution must retain attribution to both Lu's
source argument and the authors of this reconstruction, identify material
changes, and preserve the applicable CC BY 4.0 or MIT license.
