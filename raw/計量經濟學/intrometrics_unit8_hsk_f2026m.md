## Page 1

Introductory Econometrics I
Unit 8: Heteroskedasticity
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
December 3, 2026
0 / 10

---

## Page 2

Outline
(Conditional) Heteroskedasticity and Its Consequences
The WLS Approach to Heteroskedasticity
WLS with Known Heteroskedasticity
WLS with Unknown Heteroskedasticity: FGLS
The Modern Approach to Heteroskedasticity
OLS Point Estimates + Robust Standard Errors
Heteroskedasticity-Robust Versions of the t and F Statistics
1 / 10

---

## Page 3

(Conditional) Heteroskedasticity
Var(u | X1, . . . , Xk) ̸= σ2 (constant)
unconditional homoskedasticity: Var(ui) = constant ⇐ i.i.d.
conditional homoskedasticity: Var(ui | Xi1, . . . , Xik) = σ2
• Two approaches to address the issue of heteroskedasticity?
• Weighted Least Squares (WLS)
• OLS + heteroskedastcity-robust standard errors.
2 / 10

---

## Page 4

Consequence of Heteroskedasticity
• Heteroskedasticity (violation of MLR.5) does not cause bias
and inconsistency of OLS estimators ˆβ0, ˆβ1, . . . , ˆβk.
• OLS estimators are unbiased and consistent under MLR.1–4.
• But heteroskedasticity does bias ˆ︂Var( ˆβj | X) and se( ˆβj)
under homoskedasticity.
• t statistics, F statistics and confidence intervals constructed
from using unadjusted se( ˆβj) are all invalid.
• Heteroskedasticity renders OLS estimators inefficient.
• OLS is BLUE and asymptotic efficient under MLR.1–5.
3 / 10

---

## Page 5

The WLS Approach to Heteroskedasticity
• Suppose the form h of heteroskedasticity is known:
Var(ui | Xi1, . . . , Xik) = σ2 · h(Xi1, . . . , Xik)⏞ ⏟⏟ ⏞
≡hi is known
=⇒ Var
(︃ ui√hi ⃓⃓⃓⃓ Xi1, . . . , Xik )︃ = σ2hi hi = σ2
• WLS refers to OLS regression of Y∗ on X∗ 0 , X∗ 1 , X∗ 2 , . . . , X∗ k :
Yi√hi⏞⏟⏟⏞
Y∗ i
= β0
1√hi⏞⏟⏟⏞
X∗ i0
+β1
Xi1√hi⏞⏟⏟⏞
X∗ i1
+ · · · + βk
Xik√hi⏞⏟⏟⏞
X∗ ik
+ ui√hi⏞⏟⏟⏞
u∗ i
• This WLS satisfies MLR.1–5 =⇒ WLS is unbiased,
consistent, and efficient (BLUE).
4 / 10

---

## Page 6

WLS with Unknown Heteroskedasticity
• Without knowing the exact form of heteroskedasticity, the
heteroskedasticity function h(X1, . . . , Xk) must be estimated.
• To do so, one particular and fairly flexible approach is:
Var(u | X) = E[u2 | X] = σ2 exp(δ0 + δ1 X1 + · · · + δk Xk)⏞ ⏟⏟ ⏞
=h(X1,...,Xk )
=⇒ u2 = σ2 exp(δ0 + δ1 X1 + · · · + δk Xk)ν, with ν⊥⊥(X1,...,Xk ) and E[ν|X1,...,Xk ]=1
=⇒ The regression for conditional variance is :
log(u2) = log(σ2) + δ0⏞ ⏟⏟ ⏞
≡α0
+δ1 X1 + · · · + δk Xk + log(ν)⏞ ⏟⏟ ⏞
≡e
where E[e | X1, . . . , Xk] = E[log(ν) | X1, . . . , Xk] = constant.
5 / 10

---

## Page 7

Feasible GLS
Step 1: Run OLS Regression of Y on X1, . . . , Xk and obtain residuals
ˆui, i = 1, . . . , n.
Step 2: Run OLS regression for log( ˆu2 i ):
log( ˆu2 i ) = α0 + δ1 Xi1 + · · · + δk Xik + ei
=⇒ ˆhi = exp( ˆα0 + ˆδ1 Xi1 + · · · + ˆδk Xik)
Step 3: Run WLS with weights 1/
√︂
ˆhi:
Yi√︂
ˆhi
= β0
1√︂
ˆhi
+ β1
Xi1√︂
ˆhi
+ · · · + βk
Xik√︂
ˆhi
+ ui√︂
ˆhi
What happens to WLS if the variance model is misspecified?
Distinguish consistency, efficiency, and valid inference.
6 / 10

---

## Page 8

Modern Approach: OLS + HSK-Robust Inference
• It is common practice to conduct heteroskedasticity-robust
inference after OLS estimation.
• Take SLR. Assume SLR.1–4 (but not SLR.5).
Yi = β0 + β1 Xi + ui, Var(ui | Xi) ≡ σ2(Xi) ≡ σ2 i unknown
ˆβ1 = β1 +
n
∑
i=1
(Xi − X)ui
n
∑
i=1
(Xi − X)2
=⇒ Var
(︁ ˆβ1 | X )︁ =
n
∑
i=1
(Xi − X)2σ2 i
(︄
n
∑
i=1
(Xi − X)2
)︄2
SLR.5: σ2 i =σ ∀i = σ2 n
∑
i=1
(Xi − X)2
7 / 10

---

## Page 9

Consistent Estimation of Var
(︁ ˆβ1 | X )︁
• White (1980) proposes to replace σ2 i by ˆu2 i in Var( ˆβ1 | X):
ˆ︂Var HC0 ( ˆβ1 | X) =
n
∑
i=1
(Xi − X)2 ˆu2 i
(︄
n
∑
i=1
(Xi − X)2
)︄2
•
√︂
ˆ︂Var HC0 ( ˆβ1 | X) is the heteroskedasticity-consistent
(HC) or robust (White or Eicker-White) standard error,
which is justified only as the sample size becomes large.
• Robust standard errors are often found to be larger than the
usual unadjusted ones.
Note: Halbert White (1950–2012) was an influential econometrician. His 1980 Econometrica paper on
heteroskedasticity-consistent covariance matrix estimation is one of the most cited paper in economics (nearly
40,000 citations on Google Scholar now).
8 / 10

---

## Page 10

Heteroskedasticity-Robust t Statistics
• The t statistics for testing H0 : βj = c are
Usual t statistic =
ˆβj − c
unadjusted se( ˆβj) ∼ tn−k−1 under MLR.1–6
Robust t statistic =
ˆβj − c
robust se( ˆβj)
̸∼tn−k−1
d−→N(0,1) under MLR.1–4
where ˆβj is the OLS point estimate.
• In finite samples, HC0 often underestimates standard errors:
• Overly narrow CIs and over-rejection of t tests
• HC1, HC2, and HC3 make finite-sample adjustment to
HC0. All four are asymptotically equivalent.
9 / 10

---

## Page 11

Heteroskedasticity-Robust Wald Statistics
• To test multiple linear restrictions, we can use
F statistic ∼ Fq,n−k−1 under MLR.1–6
This usual F test is invalid under heteroskedasticity.
• The heteroskedasticity-robust version of the F test is called
the heteroskedasticity-robust Wald test:
Wald statistic d−→ χ2 q and F statistic = Wald statistic q under homo- skedasticity
The Wald formula requires matrix algebra and is omitted here.
• It is straightforward to report Wald statistics because many
econometrics packages now compute such statistics routinely.
10 / 10