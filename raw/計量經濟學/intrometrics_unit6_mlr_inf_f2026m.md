## Page 1

Introductory Econometrics I
Unit 6: Multiple Regression Analysis—Inference
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
October 21, 2026
0 / 26

---

## Page 2

Outline
Sampling Distributions of the OLS estimators
Testing Hypotheses About A Single β j: t Tests
Confidence Intervals
Testing A Single Linear Restriction
t Tests
Reformulating Model and t Tests
Testing Multiple Linear Restrictions: F Tests
Reporting Regression Results
1 / 26

---

## Page 3

Sampling Distributions of the OLS estimators
MLR.6 (Normality)
u | X1, . . . , Xk ∼ N(0, σ2)
MLR.1⇐⇒ Y | X1, . . . , Xk ∼ N(β0 + β1X1 + · · · + βk Xk, σ2)
Remarks.
• MLR.1–6 are called the
classical linear model (CLM)
assumptions.
• MLR.6 = MLR.4 + MLR.5
+ Normality
2 / 26

---

## Page 4

Finite-Sample Distributions of ˆβ
Theorem 4.1
Under the CLM assumptions (MLR.1–6),
ˆβj | X ∼ N (︁ βj, Var( ˆβj) )︁ (marginal normal distribution)
ˆβ | X ∼ N (︁ β, Var( ˆβ) )︁ (joint normal distribution)
where ˆβ = ( ˆβ0, ˆβ1, . . . , ˆβk)′ and var( ˆβ) is the (k + 1) × (k + 1)
variance-covariance matrix of ˆβ.
Remarks.
• Finite-sample (or exact) distributions mean they are valid
for any sample size.
• Non-normality is not a problem in large samples (Chapter 5).
3 / 26

---

## Page 5

Theorem 4.2
For the standardized ˆβj, under the CLM assumptions,
ˆβj − βj√︂
Var( ˆβj)
∼ N(0, 1) =⇒
ˆβj − βj
se( ˆβj) ∼ tn−k−1
• To see this, recall ˆσ2 = ∑n i=1 ˆu2 i /(n − k − 1).
ˆβj − βj
se( ˆβj) =
ˆβj −βj
sd( ˆβj )
ˆσ/σ =
ˆβj −βj
sd( ˆβj ) √︂
(n−k−1) ˆσ2
(n−k−1)σ2
∼ Z√︂
χ2 n−k−1
n−k−1
= tn−k−1
• MLR.6 is a key distributional assumption (homoskedasticity &
normality) for the last two equalities to hold.
4 / 26

---

## Page 6

Testing A Single Parameter: H0 : βj = c
Example.
log(wage) = β0 + β1educ + β2exper + β3tenure + u
• H0 : β1 = 0: education does not affect wages (i.e. RTE = 0)
once work experience and tenure are controlled for.
• The test statistic for H0 : β1 = 0 is:
t-statistic (or t-ratio) t ˆβ1 ≡
ˆβ1 − 0
se( ˆβ1) ∼ tn−4 under H0
i.e., tn−4 is the null (sampling) distribution of t ˆβ1 .
5 / 26

---

## Page 7

• H0 : β1 = 0 against H1 : β1 ̸= 0 (two-sided alternative) is
rejected at significance level α if:
|observed t-statistic| > q1−α/2 ⇐⇒ p-value ≤ α
where q1−α/2 is the (1 − α/2) quantile in tn−4.
• ˆβ1 is said to be statistically different from zero at significance level α.
• A common choice is α = 5% and q0.975 = 2.06 for t25.
6 / 26

---

## Page 8

• Review Slides 32-45 of Unit 3 on your own:
• Type I and Type II errors, significance levels, statistical and practical
significance, p-values, using CI for testing hypotheses etc.
• The test statistic T ∼ tn−k−1 under H0 with its α quantile qα.
• Let t denote the observed value of T.
Hypotheses
H0 : βj = c Rejection rule p-value
Two-sided H1 : βj ̸= c |t| > q1−α/2 P(|T| ≥ |t| | H0)
Right-sided H1 : βj > c t > q1−α P(T ≥ t | H0)
Left-sided H1 : βj < c t < qα P(T ≤ t | H0)
Note: The common choice: c = 0, but it is not always an interesting one; α = 1, 5, or 10%.
• Rejecting H0 provides evidence against it; failing to reject
means insufficient evidence against H0, not support for H0.
• Example 4.3. Determinants of College GPA.
7 / 26

---

## Page 9

Computing p-values for t Tests
Definition
The p-value is the probability of obtaining test results as least
as extreme as the actually observed t statistic under H0.
• Take the right-sided test: H0 : βj ≤ c against H1 : βj > c.
(observed realization) p(t) = 1 − P(T ≤ t | H0) = 1 − G0(t)
(random variable) p-value = p(T) = 1 − G0(T) ∼ Unif(0, 1)
where G0 is the null distribution of T (the cdf of T under H0).
=⇒ p-value ∼ Unif(0, 1) under H0
• The decision rule is:
Reject H0 when realized t > q1−α⏞ ⏟⏟ ⏞
T-based decision rule: yes/no
⇐⇒ Reject H0 when realized p-value < α⏞ ⏟⏟ ⏞
p-value-based decision rule:
the degree of evidence against H0
8 / 26

---

## Page 10

Interpreting p-values
The p-value can be interpreted as the marginal (or smallest)
significance level:
• The smallestgreatest value of significance level α for which the test
rejects
fails to reject H0.
• The test rejects for all levels greater than the p-value.
• E.g. p-value = 0.11 means:
T rejects H0 for all significance level α > 0.11, but fail to
reject H0 for significance level α < 0.11.
9 / 26

---

## Page 11

Confidence Intervals
• Confidence intervals (interval estimates) provide a range
of likely values for β j, and not just a point estimate ˆβj.
• We know that under the CLM assumptions,
t statistic =
ˆβj − βj
se( ˆβj) ∼ tn−k−1 =⇒ 1 − α = P
(︄
qα/2 ≤
ˆβj − βj
se( ˆβj) ≤ q1−α/2
)︄
where qα is the α quantile in tn−k−1 and qα/2 = −q1−α/2.
• The (1 − α) × 100% confidence interval for β j is:
[︂
ˆβj − q1−α/2 × se( ˆβj), ˆβj − qα/2 × se( ˆβj)
]︂
• When n − k − 1 > 50, q0.975 of t50 ≈ 2 (a rule-of-thumb CI).
• When n − k − 1 > 120, tn−k−1 ≈ N(0, 1) =⇒ q0.975 ≈ 1.96
• Example 4.8. Model of R&D Expenditures
10 / 26

---

## Page 12

• The validity of a (1 − α) × 100% confidence interval:
[︂
ˆβj − q1−α/2 × se( ˆβj), ˆβj + q1−α/2 × se( ˆβj)
]︂
relies essentially on MLR.1–6 used to construct it.
• This CI is not valid if:
• Important factors that are correlated with X are omitted
=⇒ ˆβj is biased.
• Heteroskedasticity or dependence is present
=⇒ se( ˆβj) = ˆσ2 SSTj (1−R2 j ) (Slide 18 of Unit 5) is not valid.
• u is not normally distributed
=⇒
ˆβj −βj
se( ˆβj ) ̸∼ tn−k−1 =⇒ q1−α/2 from tn−k−1 is not valid.
11 / 26

---

## Page 13

Test Statistic Inversion
• Confidence intervals and hypothesis tests are closely related:
(y, x) or ˆβj
⏞ ⏟⏟ ⏞
data
consistent?
←→ H0 : βj = c⏞ ⏟⏟ ⏞
parameter value
• For H0 : βj = c against H1 : βj ̸= c:
ˆβj ∈ ̸∈ A(c; α)⏞ ⏟⏟ ⏞
acceptance region
given c
⇐⇒ c ∈ ̸∈ CI( ˆβj; α)⏞ ⏟⏟ ⏞
given data
Fixing c =⇒ A(c; α) =
{︃
(y, x) : qα/2 ≤
ˆβj − c
se( ˆβj ) ≤ q1−α/2
}︃
=
{︃
(y, x) : c − q1−α/2 × se( ˆβj ) ≤ ˆβj ≤ c + q1−α/2 × se( ˆβj )
}︃
Fixing (y, x) =⇒ CI(y, x; α) =
{︃
βj : qα/2 ≤
ˆβj − βj
se( ˆβj ) ≤ q1−α/2
}︃
=
{︃
βj : ˆβj − q1−α/2 × se( ˆβj ) ≤ βj ≤ ˆβj + q1−α/2 × se( ˆβj )
}︃
12 / 26

---

## Page 14

ˆβj ∈ A(c; α) ⇐⇒ c ∈ CI( ˆβj; α)
Fixing c =⇒ A(c; α) =
{︃
(y, x) : c − q1−α/2 × se( ˆβj ) ≤ ˆβj ≤ c + q1−α/2 × se( ˆβj )
}︃
Fixing (y, x) =⇒ CI(y, x; α) =
{︃
βj : ˆβj − q1−α/2 × se( ˆβj ) ≤ βj ≤ ˆβj + q1−α/2 × se( ˆβj )
}︃
13 / 26

---

## Page 15

Illustrating Statistical and Practical Significance
• Suppose β ≥ 0.05 would be practically important.
0.05
CI1:
0 ˆβ = 0.08
[ ]
CI2:
0 ˆβ = 0.01
[ ]
CI3:
0 ˆβ = 0.02
[ ]
CI4:
0 ˆβ = 0.08
[ ]
CI5:
0 ˆβ = 0.08
[ ]
14 / 26

---

## Page 16

Testing A Single Linear Restriction
log(wage) = β0 + β1educ + β2exper + β3tenure + u
• Suppose H0 : β1 = β2 against H1 : β1 ̸= β2.
• The t statistic for H0 : β1 − β2 = 0 (a linear restriction) is
t =
ˆβ1 − ˆβ2
se
(︁ ˆβ1 − ˆβ2 )︁ with
se
(︁ ˆβ1 − ˆβ2 )︁ = √︂ ˆ︂Var (︁ ˆβ1 − ˆβ2 )︁ = √︂ ˆ︂Var (︁ ˆβ1 )︁ + ˆ︂Var (︁ ˆβ2 )︁ − 2 ˆ︂Cov (︁ ˆβ1, ˆβ2 )︁
• Other examples of linear restrictions:
β1 + β2 = 1, β1 = 5β2, β1 = −1/2β2 . . .
15 / 26

---

## Page 17

Model Reformulation
• Perhaps it is more convenient to define θ ≡ β1 − β2 and
reformulate the testing problem as:
H0 : θ = β1 − β2 = 0 against H1 : θ ̸= 0
• Substitute β1 = θ + β2 under H0:
log(wage) = β0 + β1educ + β2exper + β3tenure + u
H0
= β0 + (θ + β2)educ + β2exper + β3tenure + u
= β0 + θeduc + β2 (educ + exper)⏞ ⏟⏟ ⏞
new regressor
+β3tenure + u
• This is the same model as originally, but now we obtain a
standard error for θ = β1 − β2 directly.
16 / 26

---

## Page 18

F Tests for Multiple Linear Restrictions
• Let S be a subset of {1, 2, . . . , k} :
H0 : βj = 0 ∀j ∈ S⏞ ⏟⏟ ⏞
multiple linear restrictions
vs. H1 : at least one βj ̸= 0
The number of multiple hypotheses is q = #S > 1
• H0 of this type constitutes q exclusion restrictions.
• E.g. S = {1, 2}. Then H0 : β1 = β2 = 0 and q = 2
• S = {1, 2, . . . , k} and q = k is testing overall significance of
regression H0 : β1 = · · · = βk = 0.
17 / 26

---

## Page 19

Unrestricted and Restricted Models
• The unrestricted model is the model with all X’s included.
• The restricted model is the model under:
H0 : βj = 0 for j ∈ S =⇒ Xj, j ∈ S are excluded from the model
• E.g. S = {1, 2}. Then H0 : β1 = 0 and β2 = 0:
Unrestricted model: Y = β0 + β1X1 + β2X2 + · · · + βk Xk + u
Restricted model: Y = β0 + β3X3 + · · · + βk Xk + u
18 / 26

---

## Page 20

F Tests
• Under the CLM assumptions, the test statistic
F statistic ≡ (SSRr − SSRur )/q SSRur /(n − k − 1) ∼ Fq,n−k−1
• SSRr: SSR from the restricted model: Xj, j ∈ S excluded
• SSRur: SSR from the unrestricted model
• dfur = n − k − 1 and dfr − dfur = q
• MLR.6 is a key assumption (homoskedasticity & normality)
• The F statistic measures ∆SSR ≡ SSRr − SSRur ≥ 0 when
moving from the unrestricted to restricted models.
19 / 26

---

## Page 21

Example. The MLR for MLB players salary:
log(salary) = β0 + β1years + β2gamesyr + β3bavg
+ β4hrunsyr + β5rbisyr + u
• H0 : β3 = β4 = β5 = 0
• H1 : H0 is not true (at least one of β j ̸= 0, j = 3, 4, 5)
• Estimate the unrestricted model:
ˆ︂log(salary) = 11.19
(0.29)
+ 0.0689
(0.0121)
years + 0.0126
(0.0026)
gamesyr
+ 0.00098
(0.00113)
bavg + 0.0144
(0.0161)
hrunsyr + 0.0108
(0.0072)
rbisyr
n = 353, SSR = 183.186, R2 = 0.6278
20 / 26

---

## Page 22

• Estimate the restricted model (under H0)
ˆ︂log(salary) = 11.22
(0.11)
+ 0.0713
(0.0125)
years + 0.0202
(0.0013)
gamesyr
n = 353, SSR = 198.311, R2 = 0.5971
• The F statistic
F = (SSRr − SSRur )/q SSRur /(n − k − 1) = (198.311 − 183.186)/3 183.116/(353 − 5 − 1) ≈ 9.55
• The critical value F0.95(3, 347) = 2.63 (qf(0.95, 3, 347))
• Reject H0 that bavg, hrunsyr, and rbisyr have no effect on
salary.
• Does the joint testing result conflict with the insignificant t
statistics?
21 / 26

---

## Page 23

Relationship Between F and t Statistics
• In MLR, consider testing H0 : βj = c against H1 : βj ̸= c:
t statistic ≡
ˆβj − c
se( ˆβj) ∼ tn−k−1
F statistic ≡ (SSRr − SSRur )/q SSRur /(n − k − 1) ∼ F1,n−k−1
• It can be shown t2 n−k−1 = F1,n−k−1 and
F statistic =
(︄ ˆβj − c
se( ˆβj)
)︄2
= squared t statistic
• The t and F tests lead to exactly the same conclusion,
provided H1 is two-sided.
22 / 26

---

## Page 24

• It is possible that
t test rejects H0 : β1 = 0 (significance) but
F test fails to reject H0 : β1 = β2 = β3 = 0 (joint insignificant)
• The F test is for testing a group of coefficients, but it is never
the best test for a single coefficient.
• The t test is best suited for testing a single coefficient.
• It is misleading to conclude X1 is insignificant alone from the
F test.
23 / 26

---

## Page 25

F Test for General Linear Restrictions
• Sometimes the restrictions implied by a theory are more
complicated than just excluding some X’s, e.g.,
H0 : β1 = 1, β2 = 0, β3 = 0, β4 = 0⏞ ⏟⏟ ⏞
3 exclusion restrictions
Unrestricted model (1) : Y = β0 + β1X1 + β2X2 + β3X3 + β4X4 + u
Restricted model (2) : Y − X1 = β0 + u
• Then the procedure of computing the F statistic is the same:
• Estimate models (1) and (2)
• Compute SSRur and SSRr and find F statistic.
24 / 26

---

## Page 26

Reporting Regression Results
• The OLS coefficient estimates (of the key regressor) should
always be reported and interpreted (for their statistical and
practical significance).
• Report standard errors along with point estimates.
• Reporting standard errors or t-ratios?
• It is also a good idea to report confidence intervals.
• The results can be summarized in equation form, e.g.,
ˆ︂log(salary) = 10.523
(0.042)
− 0.825
(0.200)
bene f its/salary
n = 408, R2 = 0.040
• It is common practice to use regression tables.
• Do not directly copy and paste R regression output into your
paper.
25 / 26

---

## Page 27

Example. Regression results for salary-pension tradeoff for teachers.
Dependent Variable: log(salary)
Independent Variables (1) (2) (3)
benefits/salary −0.825 −0.605 −0.589
(0.200) (0.165) (0.165)
log(enroll) — 0.0874 0.0881
(0.0073) (0.0073)
log(staff) — −0.222 −0.218
(0.050) (0.050)
droprate — — −0.00028
(0.00161)
gradrate — — 0.00097
(0.00066)
Constant 10.523 10.884 10.738
(0.042) (0.252) (0.258)
Sample size 408 408 408
R2 0.040 0.353 0.361
Notes: Standard errors in parentheses.
26 / 26