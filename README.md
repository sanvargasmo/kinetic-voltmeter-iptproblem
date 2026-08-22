# Kinetic Voltmeter for an Alkaline Battery

This project explains why a discharged alkaline battery bounces more than a fresh one and develops non-invasive mechanical methods to estimate its remaining charge. I combined a continuum model of the internal ZnO formation, electrical discharge measurements, repeated acoustic drop tests, and frequency-spectrum analysis.

The central result is that the evolution of the coefficient of restitution (COR) is mainly explained by the geometry of the ZnO-rich region growing radially through the anode.

## Main result

![Continuum theory compared with drop-test measurements](results/theory_vs_experiment.png)

The error bars show the standard deviation of repeated acoustic measurements at each discharge state. The model reproduces the measured nonlinear COR evolution with a descriptive RMSE of 0.029 and $R^2=0.953$.

The initial and fully converted COR values define the mechanical endpoint responses of the model. Therefore, these statistics quantify agreement across the discharge curve; they are not an independent validation of the endpoint calibration.

## Explanation of the phenomenon

I considered four possible causes for the change in rebound:

1. battery mass loss;
2. formation of MnOOH in the cathode;
3. loss or redistribution of water during discharge;
4. formation of ZnO in the anode.

The total mass loss is negligible for the mechanical problem. The cathode reduction measured in previous work is approximately linear, whereas the measured COR is strongly nonlinear. Water content alone does not reproduce the change in rebound. The evidence instead points to the coupled chemical and structural transformation of the anode, whose zinc-particle gel becomes increasingly solid-like as ZnO forms.

The model therefore tests the hypothesis that the main change in COR comes from this internal gel-to-solid-like transition.

## Charge and ZnO production

The zinc oxidation inside the anode is represented by

```math
\mathrm{Zn}+4\mathrm{OH}^{-}
\longrightarrow
\mathrm{Zn(OH)}_{4}^{2-}+2e^{-},
```

```math
\mathrm{Zn(OH)}_{4}^{2-}
\longrightarrow
\mathrm{ZnO}+\mathrm{H}_{2}\mathrm{O}+2\mathrm{OH}^{-}.
```

One ZnO molecule is produced for every two electrons transferred. The accumulated charge, number of reactions, and amount of ZnO are therefore

```math
Q_{\mathrm{tot}}(t)=\int_{0}^{t}I(t')\,dt',
```

```math
n_{\mathrm{reactions}}(t)=\frac{Q_{\mathrm{tot}}(t)}{2e},
\qquad
N_{\mathrm{mol,ZnO}}(t)=
\frac{1}{N_A}\frac{Q_{\mathrm{tot}}(t)}{2e}.
```

Using the molar mass $M_{\mathrm{ZnO}}=81.41\,\mathrm{g\,mol^{-1}}$,

```math
m_{\mathrm{ZnO}}(t)=
\frac{M_{\mathrm{ZnO}}}{2eN_A}Q_{\mathrm{tot}}(t),
```

and its effective volume is

```math
V_{\mathrm{ZnO}}(t)=
\frac{1}{\rho_{\mathrm{eff}}}
\frac{M_{\mathrm{ZnO}}}{2eN_A}Q_{\mathrm{tot}}(t).
```

## Effective density inside the anode

The anode is not composed only of ZnO, so I estimated an effective density from the zinc content of the battery. If $\omega_{\mathrm{Zn}}$ is the zinc mass fraction,

```math
m_{\mathrm{Zn}}=\omega_{\mathrm{Zn}}m_{\mathrm{battery}}.
```

For an active cylindrical annulus of length $l$, external radius $R_{\mathrm{ext}}$, and collector radius $R_{\mathrm{cond}}$,

```math
V_{\mathrm{Zn,eff}}=
\int_{R_{\mathrm{cond}}}^{R_{\mathrm{ext}}}2\pi r l\,dr.
```

The molar density of zinc is

```math
\rho_{\mathrm{mol,Zn}}=
\frac{m_{\mathrm{Zn}}}{M_{\mathrm{Zn}}}
\frac{1}{V_{\mathrm{Zn,eff}}}.
```

Because ZnO forms where the zinc was initially located, the model takes

```math
\rho_{\mathrm{mol,ZnO}}=
\frac{m_{\mathrm{Zn}}}{M_{\mathrm{Zn}}}
\frac{1}{V_{\mathrm{Zn,eff}}},
```

and hence

```math
\rho_{\mathrm{eff}}=
\rho_{\mathrm{mol,ZnO}}M_{\mathrm{ZnO}}.
```

## Radial-growth model

Microscopy of the discharged anode shows that ZnO forms radially from the separator toward the current collector at the center. I describe the inward front by the thickness $c(t)$.

The ZnO volume is both the annular converted volume and the volume obtained from charge balance:

```math
\begin{aligned}
V_{\mathrm{ZnO}}(t)
&=\int_{R_{\mathrm{ext}}-c(t)}^{R_{\mathrm{ext}}}2\pi r l\,dr \\
&=\frac{1}{\rho_{\mathrm{eff}}}
\frac{M_{\mathrm{ZnO}}}{2eN_A}Q_{\mathrm{tot}}(t).
\end{aligned}
```

Solving for the radial front gives the equation used in the model:

```math
c(t)=R_{\mathrm{ext}}-
\sqrt{
R_{\mathrm{ext}}^{2}-
\frac{M_{\mathrm{ZnO}}}
{2eN_A\rho_{\mathrm{eff}}\pi l}
Q_{\mathrm{tot}}(t)
}.
```

The implementation restricts the front to the physical interval

```math
0\leq c(t)\leq R_{\mathrm{ext}}-R_{\mathrm{cond}}.
```

With the battery geometry and material parameters used in the experiment, the model predicts

```math
c(t_f)=0.392\ \mathrm{cm}
```

at full discharge. I measured the same distance from the published anode micrograph using Tracker and obtained

```math
c(t_f)=0.395\pm0.001\ \mathrm{cm}.
```

The difference between the central values is approximately $0.76\%$.

![ZnO radial-front measurement compared with the theoretical prediction](results/zno_front_validation.png)

## Mechanical model of the rebound

I separated the core into its ZnO-rich and remaining-gel contributions. Before the impact,

```math
K_{\mathrm{core}}=K_{\mathrm{ZnO}}+K_{\mathrm{gel}},
```

```math
K_{\mathrm{core},0}=
\frac{m_{\mathrm{ZnO}}}{2}v_0^2+
\frac{m_{\mathrm{gel}}}{2}v_0^2.
```

For a collision, the outgoing speed is written as

```math
v_f=e v_0
=e_{\mathrm{floor}}e_{\mathrm{material}}v_0,
```

where $e$ is the COR. After the rebound,

```math
K_{\mathrm{core},f}=
\frac{m_{\mathrm{ZnO}}}{2}
e_{\mathrm{floor}}^2e_{\mathrm{ZnO}}^2v_0^2
+
\frac{m_{\mathrm{gel}}}{2}
e_{\mathrm{floor}}^2e_{\mathrm{gel}}^2v_0^2.
```

Equivalently,

```math
K_{\mathrm{core},f}=
\frac{v_0^2}{2}
\left(m_{\mathrm{ZnO}}+m_{\mathrm{gel}}\right)
e_{\mathrm{floor}}^2
\left(
\frac{
m_{\mathrm{ZnO}}e_{\mathrm{ZnO}}^2+
m_{\mathrm{gel}}e_{\mathrm{gel}}^2
}{m_{\mathrm{ZnO}}+m_{\mathrm{gel}}}
\right).
```

Comparing this expression with

```math
K_{\mathrm{core},f}=
K_{\mathrm{core},0}
e_{\mathrm{floor}}^2e_{\mathrm{internal}}^2
```

gives

```math
e_{\mathrm{eff}}^2(c(t))=
e_{\mathrm{floor}}^2
\frac{
m_{\mathrm{ZnO}}(c(t))e_{\mathrm{ZnO}}^2+
m_{\mathrm{gel}}(c(t))e_{\mathrm{gel}}^2
}{
m_{\mathrm{ZnO}}(c(t))+m_{\mathrm{gel}}(c(t))
},
```

or, in the form implemented in the code,

```math
e_{\mathrm{eff}}(c(t))=
e_{\mathrm{floor}}
\sqrt{
\frac{
m_{\mathrm{ZnO}}(c(t))e_{\mathrm{ZnO}}^2+
m_{\mathrm{gel}}(c(t))e_{\mathrm{gel}}^2
}{
m_{\mathrm{ZnO}}(c(t))+m_{\mathrm{gel}}(c(t))
}
}.
```

This expression connects the changing internal geometry directly to the measured COR.

## Experimental method

I discharged an LR6 alkaline battery through a monitored circuit while an Arduino recorded voltage and current. A tube constrained the battery to a repeatable vertical fall onto a brick. At selected discharge states, I recorded several drops to improve precision.

![Experimental battery-discharge and drop-test setup](results/experimental_setup.png)

The sound waveform identifies the consecutive battery-brick impacts more precisely than direct visual height measurements. For a ballistic rebound, the height associated with the interval $\Delta t_{\mathrm{bounce}}$ is

```math
h_{\mathrm{bounce}}=
\frac{1}{2}g
\left(\frac{\Delta t_{\mathrm{bounce}}}{2}\right)^2.
```

For $N$ consecutive rebound pairs, I calculated the average COR as

```math
\mathrm{COR}=
\frac{1}{N}
\sum_{n=1}^{N}
\sqrt{\frac{h_{n+1}}{h_n}}.
```

The experimental COR increases nonlinearly with discharge and agrees with the curve obtained from $Q(t)\rightarrow c(t)\rightarrow e_{\mathrm{eff}}(t)$.

## Alternative non-invasive method

Because the impact sound is itself a mechanical response, I also studied how its frequency spectrum changes during discharge. The notebooks use `scipy.fft` to compare the dominant spectral components of the recorded bounces. The shift in the spectrum provides a second non-invasive indicator of charge state, independent of the rebound-height calculation.

![Comparison of bounce-sound frequency spectra at different discharge states](results/frequency_spectrum.png)

## Conclusions

- The COR evolution is mainly associated with the radial geometry in which ZnO forms inside the anode.
- The predicted radial growth from the separator toward the current collector agrees with the measured micrograph distance.
- The continuum mechanical model reproduces the observed nonlinear COR evolution.
- The bounce-sound frequency spectrum provides another non-invasive way to estimate the state of charge.

## Reproduce the principal result on Ubuntu

From the repository directory:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -e ".[dev]"
pytest
python scripts/run_cor_model.py
```

The command creates:

- `results/theory_vs_experiment.png`
- `results/theory_vs_experiment.json`

Open the results from WSL with:

```bash
explorer.exe "$(wslpath -w results)"
```

## Change model parameters

```bash
python scripts/run_cor_model.py \
  --outer-radius 0.0045 \
  --collector-radius 0.0005 \
  --length 0.050 \
  --formation-density 1178 \
  --gel-density 3000 \
  --zno-density 5600 \
  --shell-floor-cor 0.82 \
  --initial-cor 0.466 \
  --converted-cor 0.817 \
  --weight-mode mass \
  --output results/parameter_test.png \
  --metrics results/parameter_test.json
```

Use `python scripts/run_cor_model.py --help` to see the complete interface.

## Analyze a discharge CSV

The original acquisition format is supported without a Colab or Google Drive dependency. The CSV file must contain:

- `tiempo_s`
- `voltaje_V`
- `corriente_A`

Run:

```bash
python scripts/analyze_discharge.py path/to/datos_pila.csv
```

The processed data, integrated charge and energy, and the resulting figure are saved under `results/discharge/`.

## Repository structure

```text
data/experimental_cor.csv        Processed COR summary
notebooks/legacy/                Clean copies of the original research notebooks
scripts/run_cor_model.py         Main reproducible result
scripts/analyze_discharge.py     Charge and energy integration
src/kinetic_voltmeter/model.py   Tested physical model
tests/test_model.py              Numerical and physical checks
```

Raw audio and raw discharge files are intentionally excluded from version control. The scripts accept local files, avoiding publication of experimental recordings or private Drive paths. The notebooks under `notebooks/legacy/` preserve the original exploratory workflow with their outputs removed.

## References

1. Bhadra et al., *Journal of Materials Chemistry A* (2015).
2. Panasonic Energy Co., Ltd. (2025). *Product Safety Data Sheet: Alkaline Battery LR20, LR14, LR6, LR03, LR1, 6LR61* (Ref. No. ALMN-PSDS-E1-EN).
3. R. Cross, "The coefficient of restitution for collisions of happy balls, unhappy balls, and tennis balls," *American Journal of Physics* **68**(11), 1025-1031 (2000).
4. Advanced Power Solutions (2022). *Product datasheet: LR6 Alkaline Power (LR6 APB)*.

## Tests

The automated checks verify the charge and energy integration, physical front clipping, active-volume conservation, phase-weight normalization, calibrated COR endpoints, monotonic default evolution, and invalid-geometry rejection.

No license has been assigned to this repository.
