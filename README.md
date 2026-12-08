
# Radioactive Decay Chain Modelling Using the Bateman Equations

A computational nuclear physics project investigating the temporal evolution of radioactive isotope populations and activities using analytical solutions to coupled differential equations.

The project implements the Bateman equations in Python to model a seven-isotope decay chain, investigating radioactive equilibrium, sequential decay, isotope accumulation and long-term sample composition across timescales ranging from minutes to 100 years.

---

## Project Overview

The principal objectives of this investigation are:

- Implement the Bateman equations computationally.
- Model the time evolution of seven radioactive isotopes.
- Investigate daughter isotope build-up and equilibrium.
- Compare short-term and long-term decay behaviour.
- Analyse the relationship between isotope population and radioactive activity.
- Determine the predicted sample composition after 60 years.
- Visualise physical processes spanning multiple orders of magnitude.

---

## 1. Radioactive Decay Chain

The simplified decay sequence investigated in this project is:

$$ {}^{234}\mathrm{Th}\rightarrow{}^{234m}\mathrm{Pa}\rightarrow{}^{234}\mathrm{Pa}\rightarrow{}^{234}\mathrm{U}\rightarrow{}^{230}\mathrm{Th}\rightarrow{}^{226}\mathrm{Ra}\rightarrow{}^{222}\mathrm{Rn} $$

The initial system consists of 1 g of thorium-234, with no daughter isotopes present.

| Isotope | Half-Life |
|---|---:|
| Thorium-234 | 24.10 days |
| Protactinium-234m | 1.16 minutes |
| Protactinium-234 | 6.70 hours |
| Uranium-234 | 245,000 years |
| Thorium-230 | 75,400 years |
| Radium-226 | 1,600 years |
| Radon-222 | 3.82 days |

The substantial differences between isotope half-lives produce distinct population and activity behaviour throughout the decay chain.

This investigation uses a simplified sequential decay model rather than the complete physical decay network with all branching ratios.

---

## 2. Mathematical Framework

### Initial Isotope Population

The initial number of radioactive nuclei is calculated using:

$$ N_1(0)=\frac{m}{M}N_A $$

where:

- $m$ is the initial sample mass.
- $M$ is the molar mass.
- $N_A$ is Avogadro's constant.

### Radioactive Decay Constant

The decay constant of each isotope is determined from its half-life:

$$ \lambda_i=\frac{\ln 2}{t_{1/2,i}} $$

The decay constant determines the probability of radioactive decay per unit time.

### Coupled Differential Equations

The parent isotope population evolves according to:

$$ \frac{dN_1}{dt}=-\lambda_1N_1 $$

For subsequent isotopes in the simplified sequential chain:

$$ \frac{dN_i}{dt}=\lambda_{i-1}N_{i-1}-\lambda_iN_i $$

The first term represents production through the decay of the preceding isotope, while the second represents the loss of nuclei through radioactive decay.

### Bateman Equations

For an initially pure parent isotope and distinct decay constants, the analytical solution for the population of the nth isotope is:

$$ N_n(t)=N_1(0)\left(\prod_{i=1}^{n-1}\lambda_i\right)\sum_{i=1}^{n}\frac{e^{-\lambda_i t}}{\prod_{\substack{j=1\\j\neq i}}^{n}(\lambda_j-\lambda_i)} $$

The Bateman equations provide an analytical framework for investigating the evolution of interconnected radioactive systems.

### Radioactive Activity

The activity of each isotope is calculated using:

$$ A_i(t)=\lambda_iN_i(t) $$

Activity is measured in becquerels (Bq), where one becquerel corresponds to one nuclear decay per second.

---

## 3. Daughter Isotope Build-Up and Equilibrium

The initial investigation examines the population and activity of protactinium-234m, the first daughter isotope in the model.

For a two-isotope system, the Bateman solution reduces to:

$$ N_2(t)=\frac{\lambda_1N_1(0)}{\lambda_2-\lambda_1}\left(e^{-\lambda_1t}-e^{-\lambda_2t}\right) $$

### Population Evolution

![Protactinium-234m Population](N2_plot.png)

### Radioactive Activity

![Protactinium-234m Activity](A2_plot.png)

### Results and Interpretation

The daughter isotope is initially absent from the system.

As thorium-234 decays, protactinium-234m is produced rapidly, causing an initial increase in both population and activity.

The model predicts:

- Rapid daughter isotope accumulation during the first few minutes.
- A population and activity maximum at approximately 17.2 minutes.
- Near-equilibrium behaviour as daughter production and decay rates approach balance.

The maximum occurs when:

$$ \lambda_1N_1=\lambda_2N_2 $$

Because the parent half-life is much longer than the daughter half-life, the system approaches secular equilibrium.

Following the initial build-up period, the daughter activity closely follows the activity of the parent isotope.

---

## 4. Short-Term Population Evolution

The populations of the first four isotopes were investigated over a 30-day period.

### Logarithmic Population Evolution

![Short-Term Population Evolution](short_log.png)

### Normalised Population Evolution

![Normalised Short-Term Population](short_linear.png)

### Physical Interpretation

The results demonstrate the influence of different isotope half-lives:

- Thorium-234 progressively decreases through radioactive decay.
- Protactinium-234m rapidly approaches equilibrium with its parent.
- Protactinium-234 exhibits delayed accumulation relative to protactinium-234m.
- Uranium-234 accumulates because its decay rate is negligible over the selected timescale.

Logarithmic visualisation allows isotope populations spanning multiple orders of magnitude to be compared.

Normalised visualisation highlights the relative temporal behaviour of individual isotopes.

---

## 5. Long-Term Population Evolution

The analysis was extended to all seven isotopes over a 100-year period.

### Logarithmic Population Evolution

![Long-Term Population Evolution](long_log.png)

### Normalised Population Evolution

![Normalised Long-Term Population](long_linear.png)

### Physical Interpretation

The long-term results demonstrate the sequential nature of radioactive decay chains.

Short-lived parent and intermediate isotopes become negligible, while longer-lived daughter isotopes accumulate.

Uranium-234 becomes the dominant isotope within the simplified model because its half-life of approximately 245,000 years is substantially longer than the investigated simulation period.

The model also predicts the gradual production of thorium-230, radium-226 and radon-222.

The population of each isotope is governed by the balance between its production rate and its own radioactive decay rate.

---

## 6. Radioactive Activity Analysis

Isotope population and radioactive activity are distinct physical quantities.

An isotope with a relatively small population may exhibit substantial activity if its decay constant is sufficiently large.

The relationship between population and activity is:

$$ A=\lambda N $$

### Short-Term Activity

![Short-Term Radioactive Activity](activity_short.png)

### Long-Term Activity

![Long-Term Radioactive Activity](activity_long.png)

### Physical Interpretation

The activity analysis demonstrates that:

- Short-lived isotopes can exhibit high activity despite relatively small populations.
- Long-lived isotopes can accumulate substantial populations while exhibiting lower activity per nucleus.
- The dominant contribution to radioactive activity changes as the decay chain evolves.
- Half-life determines both the rate of isotope depletion and the relationship between population and activity.

These results highlight why isotope abundance alone is insufficient to characterise radioactive activity.

Logarithmic plots are particularly useful for comparing radioactive activities spanning several orders of magnitude.

---

## 7. Predicted Sample Composition After 60 Years

The mass of each isotope is determined from its calculated population:

$$ m_i(t)=\frac{N_i(t)}{N_A}M_i $$

where:

- $N_i(t)$ represents the calculated isotope population.
- $N_A$ is Avogadro's constant.
- $M_i$ represents the isotope molar mass.

After 60 years, the simplified model predicts:

- Uranium-234 dominates the sample composition.
- The initial thorium-234 population becomes negligible.
- Trace quantities of subsequent daughter isotopes are present.

This result demonstrates how radioactive decay chains can evolve towards the accumulation of long-lived isotopes over extended timescales.

---

## 8. Key Scientific Findings

| Investigation | Result |
|---|---|
| Number of isotopes modelled | 7 |
| Initial sample mass | 1 g |
| Daughter population and activity maximum | Approximately 17.2 minutes |
| Short-term simulation | 30 days |
| Long-term simulation | 100 years |
| Composition evaluation | After 60 years |
| Predicted dominant long-term isotope | Uranium-234 |
| Mathematical framework | Bateman equations |

The investigation demonstrates the relationship between radioactive half-life, isotope accumulation, activity and equilibrium.

The results are analytical model predictions rather than experimentally measured isotope populations.

---

## 9. Repository Structure

```text
radioactive-decay-chain-modelling/
|
|-- decay_chain.py
|-- README.md
|-- requirements.txt
|-- .gitignore
|
|-- N2_plot.png
|-- A2_plot.png
|-- population.png
|-- short_linear.png
|-- short_log.png
|-- long_linear.png
|-- long_log.png
|-- activity_short.png
|-- activity_long.png
```

The repository contains the Python implementation, scientific visualisations and documentation of the mathematical framework and physical findings.

---

## 10. Software and Technologies

| Technology | Application |
|---|---|
| Python | Computational physics |
| NumPy | Numerical evaluation and array operations |
| Matplotlib | Scientific visualisation |
| LaTeX | Mathematical and scientific documentation |
| Git/GitHub | Version control and research documentation |

### Scientific Skills Demonstrated

- Nuclear physics
- Computational physics
- Radioactive decay modelling
- Coupled differential equations
- Analytical mathematical methods
- Scientific Python programming
- Numerical analysis
- Scientific data visualisation
- Physical interpretation of computational results

---

## 11. Installation and Reproducibility

Clone the repository:

```bash
git clone https://github.com/cescalx/radioactive-decay-chain-modelling.git
cd radioactive-decay-chain-modelling
```

Create and activate a Python virtual environment:

```bash
python3 -m venv venv
source venv/bin/activate
```

Install the required dependencies:

```bash
python3 -m pip install -r requirements.txt
```

Run the computational model:

```bash
python3 decay_chain.py
```

The Python script evaluates the isotope populations and activities over the selected timescales and generates the corresponding scientific visualisations.

---

## 12. Model Assumptions and Limitations

The investigation assumes:

- An initially pure thorium-234 sample.
- Constant radioactive decay parameters.
- A simplified sequential decay chain.
- No external production or removal of isotopes.
- Analytical population evolution governed by the Bateman equations.

The model does not account for all physical branching ratios, subsequent radon daughter isotopes or material transport processes.

In particular, the implemented sequential treatment of protactinium-234m and protactinium-234 is a simplification of the physical decay network.

Analytical expressions involving widely separated decay constants may also introduce floating-point precision limitations, particularly when evaluating very small populations over extended timescales.

Consequently, the results should be interpreted within the assumptions of the implemented model.

---

## 13. Future Improvements

Potential extensions include:

- Incorporating experimentally evaluated nuclear decay branching ratios.
- Extending the model to the complete uranium-238 decay series.
- Comparing analytical Bateman solutions with numerical ODE solvers.
- Implementing a matrix-exponential solution.
- Investigating numerical stability across extreme timescales.
- Including uncertainties in nuclear decay parameters.
- Comparing results with evaluated nuclear data libraries.

These extensions would improve the physical completeness and numerical robustness of the model.

---

## Conclusion

This project demonstrates the application of analytical mathematics and computational methods to fundamental nuclear physics.

Using the Bateman equations, the investigation reproduces characteristic radioactive decay behaviour, including daughter isotope accumulation, equilibrium, sequential decay and long-term population evolution.

The daughter isotope population and activity reach a maximum at approximately 17.2 minutes, demonstrating the balance between isotope production and radioactive decay.

Extending the model to 100 years illustrates the importance of isotope half-life in determining long-term population evolution. After 60 years, uranium-234 is predicted to dominate the sample composition.

The project combines theoretical physics, mathematical modelling, scientific programming and critical interpretation of computational results.

---

## References

1. H. Bateman, *The Solution of a System of Differential Equations Occurring in the Theory of Radioactive Transformations*, 1910.
2. K. S. Krane, *Introductory Nuclear Physics*, Wiley, 1987.
3. J. Lilley, *Nuclear Physics: Principles and Applications*, Wiley, 2001.
4. International Atomic Energy Agency, [Live Chart of Nuclides](https://www-nds.iaea.org/).
5. National Nuclear Data Center, [Brookhaven National Laboratory](https://www.nndc.bnl.gov/).

---

## Author

**Carolina Escalante**

BSc (Hons) Physics with Astrophysics  
Queen Mary University of London

Research interests: astrophysics, quantum mechanics, black hole physics, general relativity, gravitational waves and scientific computing.

[LinkedIn](https://www.linkedin.com/in/cescalx) | [GitHub](https://github.com/cescalx)
