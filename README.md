# Sharp local stability with one eigenstress of multiplicity pattern (2,1)

Partial solution for [PC-90197](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90197) by Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Proof](proof.pdf) · [Source and references](proof.md) · [Research log](log.md) · [Diagnostics](checks.txt) · [Dated research operations](trace/actions.jsonl)

Near every spheroid aligned with the simple stress axis, and near a full-measure residual set of general ellipsoids independent of the stress ratio, uniform strain forces an ellipsoid. The perturbed domain need have no symmetry. The neighborhood is local in $C^4$. For nonzero ratio the normalized radial error in $H^{1/2}$ is at most a constant times the RMS strain error except for an explicit sequence at aligned spheroids, where the optimal exponent is $1/2$. For zero ratio a linear $H^{-1/2}$ estimate holds at every ellipsoid, with the index sharp at aligned spheroids.

Our [earlier proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2021) gave qualitative sphere rigidity and had potentially exceptional stress ratios near other ellipsoids. Here the generic test avoids a union over uncountably many stresses. At a spheroid, polynomiality of the second-order limiting field truncates the angular tail, and a strictly signed resolvent derivative rules out the remaining kernel mode. General bounded connected Lipschitz inclusions are not settled.

## Optional checks

Expert track, no official checker. All proofs are analytic. From this directory with CPython 3.12.3 and assertions enabled:

    python3 -m pip install python-flint==0.9.0 mpmath==1.3.0 numpy==2.5.5 scipy==1.18.1
    python3 -B moments.py
    OPENBLAS_NUM_THREADS=1 python3 -B axial.py
    python3 -B physical.py
    OPENBLAS_NUM_THREADS=1 python3 -B tilt.py

The first script uses rational arithmetic and Arb enclosures. The next two compare the physical-space kernels and Fourier calculation. The last tests the tilted projection numerically. Floating point discrepancies may vary across machines; the finite tests do not certify the infinite-dimensional statements.

Text and data CC BY 4.0; code Apache-2.0. Research, drafting and verification assisted by OpenAI Codex (gpt-6.3-astra xhigh).
