# APM1205 Linear Models — Summative Assessment 2
## Regression Diagnostics, Collinearity, Model Selection, Bayesian Model Averaging, Model Validation, and Response Surface Modeling of Clinical Diabetes Progression

**Author:** Bonn Andrei M. Buenaventura  
**Program:** BS Applied Mathematics with Specialization in Mathematical Finance — Far Eastern University - Manila  
**Course:** APM1205 — Linear Models  
**Reproducible Random Seed:** `SEED = 1205`

---

## 1. Research Problem
Type 2 diabetes mellitus exhibits substantial patient-to-patient heterogeneity in clinical progression over a one-year horizon. This study investigates which baseline physiological indicators and blood-serum biomarkers linearly and nonlinearly explain one-year quantitative diabetes disease progression, diagnoses violations of classical linear model assumptions (unusual observations, heteroscedasticity, functional-form nonlinearity, and biochemical multicollinearity), evaluates model uncertainty via Bayesian Model Averaging, validates generalizability on an independent confirmatory split, and models cardiometabolic synergy via second-order response surface regression.

## 2. Dataset Source and Citation
- **Dataset:** Efron et al. (2004) Clinical Diabetes Progression Dataset (unscaled original clinical units, $n = 442$ patients, 10 baseline predictors, 1 continuous response `progression`).
- **Primary Citation:** Efron, B., Hastie, T., Johnstone, I., & Tibshirani, R. (2004). *Least Angle Regression* (with discussion). *The Annals of Statistics*, 32(2), 407–499. https://doi.org/10.1214/009053604000000067
- **Original Unscaled Source URL:** https://www4.stat.ncsu.edu/~boos/var.select/diabetes.html (also distributed publicly via `scikit-learn`'s `sklearn.datasets.load_diabetes(as_frame=True, scaled=False)` under BSD license).
- **Local Copy:** Included in `data/diabetes_efron2004.csv` (with `sex` recoded to `{0, 1}` and serum columns renamed `tc, ldl, hdl, tch, ltg, glu` for clarity).

## 3. Repository Structure
```text
APM1205_SA2_Linear_Models/
├── APM1205_SA2_Analytical_Report.pdf   # Final publication-quality analytical report (PDF)
├── APM1205_SA2_Linear_Models.ipynb     # Complete executable & pre-rendered Jupyter Notebook (Colab-ready)
├── README.md                           # Project overview, citations, and reproduction guide
├── requirements.txt                    # Python package requirements
├── data/
│   └── diabetes_efron2004.csv          # Cleaned unscaled Efron et al. (2004) dataset (442 x 11)
├── src/
│   └── run_full_analysis.py            # Standalone executable Python reproduction script
└── figures/
    ├── fig01_eda_distributions.png
    ├── fig02_eda_relationships.png
    ├── fig03_diagnostics_influence.png
    ├── fig04_diagnostics_assumptions.png
    ├── fig05_cr_plots.png
    ├── fig06_remedial_comparison.png
    ├── fig07_collinearity_heatmap_vif.png
    ├── fig08_model_selection_curves.png
    ├── fig09_bma_weights_pips.png
    ├── fig10_validation_comparison.png
    ├── fig11_polynomial_curves.png
    └── fig12_response_surface.png
```

## 4. Software and Packages Used
- Python 3.10+
- `numpy`, `pandas`, `scipy`
- `statsmodels` (OLS, WLS, HC3 robust covariance, Breusch-Pagan, White, VIF, Influence diagnostics, LOWESS)
- `scikit-learn` (`load_diabetes`, `KFold`, `train_test_split`)
- `matplotlib`, `seaborn` (including `mpl_toolkits.mplot3d` for 3D response surfaces)

## 5. Instructions for Reproducing the Analysis

### Option A: Google Colab (Recommended — Zero Setup)
1. Open [Google Colab](https://colab.research.google.com/).
2. Upload `APM1205_SA2_Linear_Models.ipynb` (or load it directly from your GitHub repository URL).
3. Click **Runtime → Run all**. All required packages (`numpy`, `pandas`, `scipy`, `statsmodels`, `scikit-learn`, `matplotlib`, `seaborn`) are pre-installed in Colab, and all 12 diagnostic figures render inline automatically.

### Option B: Local Python / Jupyter Environment
```bash
# 1. Clone the repository and navigate inside
git clone <your-github-repo-url>
cd APM1205_SA2_Linear_Models

# 2. Install dependencies
pip install -r requirements.txt

# 3. Run the Jupyter Notebook interactively
jupyter notebook APM1205_SA2_Linear_Models.ipynb

# OR run the standalone script directly (headless mode)
HEADLESS=1 python src/run_full_analysis.py
```

## 6. Highlights of Key Results
- **Initial Full OLS:** $R^2 = 0.5177$, Adjusted $R^2 = 0.5066$, $F(10, 431) = 46.27$ ($p < 10^{-61}$), RMSE $= 54.15$.
- **Diagnostics I (Influence):** Zero formal outliers (max $|t_i^*| = 2.925$, Bonferroni $p = 1.000$); low maximum Cook's distance ($D_{382} = 0.0245 \ll 0.5$). All $n = 442$ patients retained.
- **Diagnostics II (Assumptions & Remedies):** Normal residuals (Shapiro-Wilk $p = 0.6162$), statistically significant heteroscedasticity (Breusch-Pagan $p = 0.0035$), and mild nonlinearity (RESET $p = 0.0052$). Resolved via $\sqrt{Y}$ (Box-Cox $\hat{\lambda} = 0.45$, BP $p = 0.0977$, RESET $p = 0.0773$), Two-Stage WLS (weighted BP $p = 0.7762$), and verified via HC3 robust SEs.
- **Diagnostics III (Collinearity):** Severe lipid-panel collinearity ($	ext{VIF}_{	ext{tc}} = 59.20, 	ext{VIF}_{	ext{ldl}} = 39.19, \kappa = 21.68$) causing sign reversals in `tc` and `hdl`. Dropping `tc` and `tch` collapses max VIF to $1.98$ and restores the protective negative slope of `hdl`.
- **Model Selection (1,023 Subsets):** BIC selects parsimonious, collinearity-free M3 (`sex, bmi, bp, hdl, ltg`, max VIF $= 1.54$), while AIC/AICc/$C_p$/LOOCV/GCV favor M4 (`sex, bmi, bp, tc, ldl, ltg`).
- **Bayesian Model Averaging:** 9 models survive symmetric Occam's Window ($\Delta	ext{BIC} \le 6$); `sex, bmi, bp, ltg` achieve $	ext{PIP} = 1.000$. BMA improves out-of-sample CV RMSE over single-model selection.
- **Independent 50/50 Validation (`SEED = 1205`):** Confirmatory refit replicates all five core predictors ($p \le 0.028$) while exposing post-selection overfitting in `glu` ($p = 0.0183 	o 0.3120$).
- **Polynomial & Interaction Surfaces:** Significant cubic S-curve in `ltg` ($p = 0.0001$) and synergistic **`bmi × bp` interaction** ($F(1, 435) = 11.23, p = 0.0009$), achieving $	ext{BIC} = 4811.64$ — outperforming every additive linear model.
