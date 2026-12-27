## Page 1

Introductory Econometrics I
Unit 7: OLS Asymptotics in Multiple Regression Analysis
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
November 19, 2026
0 / 19

---

## Page 2

Outline
Motivation of Asymptotic (Large Sample) Analysis
Consistency of OLS ˆβj
OLS As Best Linear Approximation
Asymptotic Analog of OVB
Asymptotic Normality of OLS ˆβj and Large-Sample Inference
1 / 19

---

## Page 3

Motivation of Asymptotic Analysis
• So far we focused on properties of OLS in the classical linear
model (CLM) that hold for any sample size:
• Unbiasedness under MLR.1–4.
• Finite-sample variance formulas under MLR.1–5.
• Gauss-Markov Theorem (BLUE) under MLR.1–5.
• Exact sampling distributions under MLR.1–6.
• This CLM framework is not particularly well adapted to the
study of economic phenomena. Economic data usually exhibit
nonnormality, heteroskedasticity, and serial correlation.
• These finite-sample properties are rarely easy to establish
outside of the CLM framework.
• Large-sample or asymptotic properties of OLS are fairly
easily established using the powerful (W)LLN and CLT.
• Consistency under MLR.1–4
• Asymptotic normality/tests under MLR.1–5
2 / 19

---

## Page 4

Consistency of OLS
Theorem 5.1
Under MLR.1–4, plim( ˆβj) = βj or ˆβj p −→ βj, j = 0, 1, . . . , k.
• Take SLR, SLR.4 =⇒ Cov(X, u) = 0:
plim( ˆβ1) = plim
(
β1 +
ˆCov(X, u)
ˆVar(X)
)
(∗)
= β1 + Cov(X, u) Var(X) = β1
Assumption MLR.4′ (Zero Covariance)
E[u] = 0 and Cov(Xj, u) = E[Xju] = 0 for j = 1, 2, . . . , k.
3 / 19

---

## Page 5

Consistency of ˆβj
• If the sample size is suﬀiciently large, then ˆβj will arbitrarily
close to the true value βj with high probability.
• Consistency is a minimal property for an estimator to be a
“good” estimator.
“If you can’t get it right as n goes to infinity,
you shouldn’t be in this business.”—Clive W. J.
Granger, as quoted in Wooldridge (2025, p. 168)
4 / 19

---

## Page 6

Review of Weak Law of Large Numbers
Theorem: Weak Law of Large Numbers (WLLN)
• If Yi ∈ Rk are i.i.d., h(y) : Rk → Rq, and E∥h(Y)∥ < ∞,
then as n → ∞,
ˆµn ≡ 1 n n ∑ i=1 h(Yi) p −→ E[h(Y)] ≡ µ
• A special case when h(y) = y with k = q = 1:
¯Yn p −→ E[Y]
• Example of the convergence in probability of sample moments:
• If E[Y2] < ∞, then 1 n ∑n i=1 Y2 i p −→ E[Y2].
• If E|Y|m < ∞, then 1 n ∑n i=1 |Yi |m p −→ E|Y|m.
• If E[exp(Y)] < ∞, then 1 n ∑n i=1 exp(Yi ) p −→ E[exp(Y)].
• If E[log(Y)] < ∞, then 1 n ∑n i=1 log(Yi ) p −→ E[log(Y)]. 5 / 19

---

## Page 7

Proof of (∗)
The goal is to show:
ˆCov(X, u)
ˆVar(X) =
1
n−1 ∑n i=1(Xi − ¯X)ui
1
n−1 ∑n i=1(Xi − ¯X)2
p
−→ Cov(X, u) Var(X)
The desired convergence result follows since as n → ∞,
1
n − 1
n
∑
i=1
(Xi − ¯X)ui = n n − 1 1 n n ∑ i=1 (Xi − µX + µX − ¯X)ui
= n n − 1|{z}
→1
( 1
n
n
∑
i=1
(Xi − µX )ui
| {z }
p
−→E[(X−µX )u]=Cov(X,u)
+ 1 n n ∑ i=1 (µX − ¯X)ui | {z }
=(µX − ¯X) ¯u p −→0
)
p
−→ Cov(X, u)
1
n − 1
n
∑
i=1
(Xi − ¯X)2 = n n − 1|{z}
→1
1
n
(
n
∑
i=1
X2 i − n ¯X2
)
p
−→ E[X2] − E[X]2 = Var(X)
6 / 19

---

## Page 8

OLS As Best Linear Approximation
• Recall
MLR.1 & 4 =⇒ E[Y | X1, . . . , Xk] = β0 + β1 X1 + · · · + βk Xk
which is not guaranteed under MLR.1 & 4′.
• Nevertheless, MLR.4′ is useful in interpreting OLS as the best
linear approximation: (Exercise. Show the following.)
(β0, β1) = arg min b0,b1 E[(Y − b0 − b1 X)2]
= arg min
b0,b1
E[(E[Y | X]| {z }
possbily
nonlinear
−b0 − b1 X)2]
where β1 = Cov(X,Y) Var(X) and β0 = E[Y] − β1E[X].
7 / 19

---

## Page 9

Asymptotic Analog of OVB
True mode : Y = β0 + β1 X1 + β2 X2 + u
Misspecified model : Y = β0 + β1 X1 + (β2 X2 + u)| {z }
≡v (new error)
• Recall in Unit 5, we have ˜β1 = ˆβ1 + ˆβ2 ˜δ1 and under MLR.1–4:
E[ ˜β1 | X] = β1 + β2 ˜δ1
• Now under MLR.1–4′:
plim( ˜β1) = β1 + Cov(X1, v) Var(X1) = β1 + Cov(X1, β2 X2 + u) Var(X1)
= β1 + β2
Cov(X1, X2)
Var(X1)| {z }
=δ1
= β1 + β2δ1|{z}
OVB
8 / 19

---

## Page 10

Asymptotic Normality and Large-Sample Inference
• Without imposing MLR.6: u | X1, . . . , Xk ∼ N(0, σ2), it is
not guaranteed that in finite samples:
ˆβ ∼ Normal; t statistic ∼ tn−k−1; and F statistic ∼ Fq,n−k−1
and their exact distributions are generally unknown and
diﬀicult to derive.
• Fortunately, MLR.6 plays no role in unbiasedness,
consistency, and BLUE of the OLS estimators.
• Without MLR.6, MLR.1–5 suﬀice to establish asymptotic
normality of OLS estimators by means of WLLN and CLT.
9 / 19

---

## Page 11

Review of CLT and Asymptotic Normality
Theorem: Central Limit Theorem (CLT)
Suppose Y1, . . . , Yn are i.i.d. with E[Yi ] = µ and Var(Yi ) = σ2 < ∞. Then
as n → ∞,
¯Yn − µ
σ/√n d−→ N(0, 1) ⇐⇒ √ n( ¯Yn − µ) = 1√n n ∑ i=1 (Yi − µ) d−→ N ( 0, E[(Y − µ)2]| {z } =σ2 )
• Applying CLT to SLR, we write
ˆβ1 = β1 + ∑n i=1(Xi − ¯X)ui ∑n i=1(Xi − ¯X)2
• The normalized and centered ˆβ1 is
√
n( ˆβ1 − β1) =
1√n ∑n i=1(Xi − ¯X)ui
1
n ∑n i=1(Xi − ¯X)2
d−→ N(0, Var(X)σ2) Var(X) = N ( 0, σ2 Var(X) )
where
E[(Xi − ¯X)ui ] SLR.4′ = 0 and E[(Xi − ¯X)2u2 i ] SLR.5= σ2 E[(Xi − ¯X)2]| {z }
=(n−1)/nVar(X)
→ σ2Var(X)
10 / 19

---

## Page 12

Asymptotic Normality of OLS Estimators
Theorem 5.2
Under MLR.1–5, as n → ∞,
(1) The normalized and centered ˆβj is asymptotically
normally distributed:
√
n( ˆβj − βj) d−→ N ( 0, σ2/a2 j ) , a2 j = Var(Xj)(1 − ϱ2 j )
where
• σ2/a2 j is the asymptotic variance of √n( ˆβj − βj).
• ϱ2 j = population R-squared = Var(α′ X−j ) Var(Xj ) = 1 − Var(rj ) Var(Xj ) from auxiliary
regression: Xj = α0 + ∑k ℓ=1,ℓ̸=j αℓ Xℓ + rj = α′ X−j + rj.
Exercise. Adapt the arguments from the previous slide to prove
Theorem 5.2 (1) for the MLR OLS estimator ˆβ1 = ∑n i=1 ˆri1Yi ∑n i=1 ˆr2 i1 . 11 / 19

---

## Page 13

Consistent Estimation of Avar
(√n( ˆβj − βj) )
• Theorem 5.2 (1) gives the asymptotic variance:
Avar
(√
n( ˆβj − βj) ) = σ2 Var(Xj)(1 − ϱ2 j )
which can be consistently estimated by:
ˆAvar (√ n( ˆβj − βj) ) = ˆσ2 n−1SSTj(1 − R2 j )
=⇒ ˆAvar( ˆβj − βj) = ˆσ2 SSTj(1 − R2 j ) Theorem 3.2= ˆVar( ˆβj | X)
=⇒ asymptotic se( ˆβj) ≡
√
ˆavar( ˆβj) =
√
ˆVar( ˆβj | X) = se( ˆβj)
12 / 19

---

## Page 14

Theorem 5.2 (Cont’d)
(2) plim( ˆσ2) = σ2 and plim( ˆσ) = σ.
Proof.
Take SLR. Plugging in ˆui = ui − ¯u + (Xi − ¯X)(β1 − ˆβ1) yields:
ˆσ2 = 1 n − k − 1 n ∑ i=1 ˆu2 i = n n − k − 1| {z }
p
−→1
(
1
n
n
∑
i=1
(ui − ¯u)2
| {z }
p
−→E[u2 ]=σ2
+ 2 (β1 − ˆβ1)| {z }
p
−→0
1
n
n
∑
i=1
(ui − ¯u)(Xi − ¯X)
| {z }
p
−→E[uX]=0
+ (β1 − ˆβ1)2 | {z }
p
−→0
1
n
n
∑
i=1
(Xi − ¯X)2
| {z }
p
−→Var(X)
)
p
−→ σ2 and plim( ˆσ) = plim (√ ˆσ2) = √ plim( ˆσ2) = √ σ2 = σ.
13 / 19

---

## Page 15

Theorem 5.2 (Cont’d)
(3) t-statistic =
ˆβj −βj
se( ˆβj ) =
√n( ˆβj −βj )√nse( ˆβj ) d−→ N(0, σ2 /a2 j ) σ/aj = N(0, 1).
• Remark.
se( ˆβj) =
√
ˆVar( ˆβj | X) =
vuu√ ˆσ2/n
n−1SSTj(1 − R2 j )
p
−→ 0 at the rate of 1√n
where ˆσ2 p −→ σ2 and n−1SSTj(1 − R2 j ) p −→ Var(Xj)(1 − ϱ2 j ) ≡ a2 j .
√
n · se( ˆβj) =
√
nˆVar( ˆβj | X) =
vuu√ ˆσ2
n−1SSTj(1 − R2 j )
p
−→ σ aj which is a constant.
• Since ˆσ p −→ σ, the replacement of sd( ˆβj) by se( ˆβj):
• Does not affect the asymptotic distribution of t statistic.
• But does affect its exact distribution under MLR.1–6.
14 / 19

---

## Page 16

Example 5.2: SEs in the Birth Weight Regression
• The BWGHT data to estimate:
ˆlog(BW) = ˆβcigs × cigarettes smoked per day + ˆβ f i × log(family income)
• se( ˆβcigs) = 0.00086 using all observations n = 1388.
• se1( ˆβcigs) = 0.0013 using the first half of obs n1 = 694.
• The theory predicts that when the sample size doubles, the
standard error is expected to decrease by 1/
√
2 ≈ 0.707.
• Indeed,
se( ˆβcigs)
se1( ˆβcigs) = 0.00086 0.0013 = 0.662 ≈ 0.707
15 / 19

---

## Page 17

Asymptotic Standard Error and Asymptotic Inference
When u is NOT assumed to be normally distributed,
• se( ˆβj) is sometimes called the asymptotic standard error.
• t statistics
ˆβj −βj
se( ˆβj ) are called asymptotic t statistics.
• The asymptotic confidence interval is constructed from
asymptotic standard error, e.g., [ ˆβj ± 1.96 · se( ˆβj)]
• These are the same quantities in Chapter 4, with the
understanding that they have only large-sample justification
without MLR.6.
16 / 19

---

## Page 18

• From a practical perspective, it is just as legitimate that
without MLR.6, as n → ∞,
t statistic =
ˆβj − βj
se( ˆβj)
d−→ N(0, 1) and tn−k−1 d−→ N(0, 1)
=⇒ t statistic a∼ tn−k−1 d−→ N(0, 1)
F statistic = (SSRr − SSRur )/q SSRur /(n − k − 1) d−→ χ2 q /q and Fq,n−k−1 d−→ χ2 q /q
=⇒ F statistic a∼ Fq,n−k−1 d−→ χ2 q /q
17 / 19

---

## Page 19

Practical Implications
• It is conventional to use the tn−k−1 and Fq,n−k−1 distributions
for critical values and p-values for t and F tests, respectively.
• This practice has three justifications:
• Normal errors: These are the exact null distributions.
• Nonnormal errors: These approximate the exact but unknown
distribution, with approximations improving as n increases.
• Higher critical values: Their critical values exceed those of
the respective limiting distributions N(0, 1) and χ2 q /q, making
rejection less likely.
=⇒ The tests are more prudent or conservative.
18 / 19

---

## Page 20

• Fq,n−k−1 d−→ χ2 q q as n increases.
• Fq,n−k−1 has larger critical values than its limit χ2 q /q.
19 / 19