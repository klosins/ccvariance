# Horvitz-Thompson and Hájek estimators

- [Explain that OLS doesn't use the design's  inverse treatment probabilities]

- `cc_estimate(fit, design)` defaults to `estimator = "hajek"`.
- Hájek subtracts inverse-probability weighted arm means, normalizing each arm by its realized weighted count.
- The estimate is $\hat\tau_H=\hat\tau+\frac{\sum_i D_i e_i/\pi_i}{\sum_i D_i/\pi_i}-\frac{\sum_i(1-D_i)e_i/(1-\pi_i)}{\sum_i(1-D_i)/(1-\pi_i)}$.
- [Explain why we'd use Hajek]

- `cc_estimate(fit, design, estimator = "ht")` computes the Horvitz-Thompson difference using the known number $N$ of regression rows
- [Explain why we'd use HT]
