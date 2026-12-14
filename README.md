# Two Kähler scalars and the Carter family

Ronak Patel · Avon Labs

[Read the paper (PDF)](Manuscript.pdf) · [LaTeX source](Manuscript.tex) · [Markdown](Manuscript.md) · [Scope & limitations](LIMITATIONS.md) · [License](LICENSE)

## Overview

Two prescribed scalar curvatures $\widehat{R}_s = 12(m + s b)/z_s$ ($s = \pm 1$) determine the Einstein subclass of a separated pair of complex Kähler structures if and only if the separated metric functions form the four-parameter Plebański–Carter / Kerr–NUT–(A)dS quartics, leaving the cosmological constant free. From these data we reconstruct the local Kerr–NUT–(A)dS metric in a fixed gauge, recover the exact chiral Weyl decomposition $\Psi_2^{(s)} = -(m + s b)/z_s^3$, establish the exact bundle Sparling closure $d(\sigma_i + \Lambda\eta_i) = -\Gamma_{ij} \wedge (G_{jk} + \Lambda\delta_{jk})\eta_k$, and prove the projective Frobenius single-chirality obstruction $-6 t^2 (m + s b) z_s^{-3} \partial_t$, matching the static limit to the Schwarzschild construction of Adamo, Araneda, Seet, and Sharma.

## Reproducible verification

Two independent exact verification scripts check all coordinate, moving-frame, Cartan, and rotating-limit identities (`107` check groups / `5,646` component slots, plus `24` adversarial mutations rejected). Run from the repository root with Python 3 and SymPy:

```sh
sha256sum -c SHA256SUMS.txt
python3 verify_primary.py
python3 verify_independent.py
```

See [LIMITATIONS.md](LIMITATIONS.md) for the exact local chart scope and caveats.

## License

Verification code is released under the MIT License; the manuscript (`Manuscript.pdf`, `Manuscript.tex`, `Manuscript.md`, `Manuscript.html`) is licensed under CC BY 4.0. See [LICENSE](LICENSE).
