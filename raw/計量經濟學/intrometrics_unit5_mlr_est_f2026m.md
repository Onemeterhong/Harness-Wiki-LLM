<!-- Page 1 -->
Introductory Econometrics I
Unit 5: Multiple Regression Analysis—Estimation
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
October 15, 2026
0 / 25

<!-- Page 2 -->
Outline
Mechanics and Interpretation of OLS in MLR
OLS Mechanics
Partialling-Out (Ceteris-Paribus) Interpretation
Goodness of Fit:R 2 and R
2
Expected Value & Variance of the OLS Estimators
Omitted Variable Bias (OVB)
Including Irrelevant Variables
Good Controls and Bad Controls
Efficiency of OLS: Gauss-Markov Theorem
1 / 25

<!-- Page 3 -->
MLR Introduction
• Given a random sample, the MLR model withkregressors is:
Yi =β 0 +β 1Xi1 +β 2Xi2 +...+β kXik⏞ ⏟⏟ ⏞
≡X′
i β
+ui
whereX i =
(︁
1X i1 ···X ik
)︁′ andβ=
(︁
β0 β1 ···β k
)︁′.
• The OLS estimators are chosen to minimize:
( ˆβ0, ˆβ1, . . . , ˆβk) =arg min
b0,...,b k
n
∑
i=1
(Yi−b 0−b 1Xi1−···−b kXik)2
⏞ ⏟⏟ ⏞
SSE(b0,b1,...,b k)
• The index ofX iℓ,i=1, . . . ,nandℓ=1, 2, . . . ,k.
2 / 25

<!-- Page 4 -->
MLR with Two Regressors
3 / 25

<!-- Page 5 -->
• The OLS estimates ˆβ0, ˆβ1, . . . , ˆβk satisfy thek×1F.O.C.’s:
∂SSE
∂b0
=
n
∑
i=1
ˆui =
n
∑
i=1
(Yi− ˆβ0− ˆβ1Xi1−···− ˆβkXik) =0
∂SSE
∂b1
=
n
∑
i=1
Xi1 (Yi− ˆβ0− ˆβ1Xi1−···− ˆβkXik)⏞ ⏟⏟ ⏞
= ˆui
=0
...
∂SSE
∂bk
=
n
∑
i=1
Xik (Yi− ˆβ0− ˆβ1Xi1−···− ˆβkXik)⏞ ⏟⏟ ⏞
= ˆui
=0
4 / 25

<!-- Page 6 -->
Using OLS Estimates
• Analogous to SLR,
predicted value: ˆYi = ˆβ0 + ˆβ1Xi1 +···+ ˆβkXik
residual:u i =Y i− ˆYi
• Algebraic properties of OLS estimates:
(1)
n
∑
i=1
ˆui =0=⇒(3)
n
∑
i=1
yi =
n
∑
i=1
ˆyi
(2)
n
∑
i=1
xij ˆui =0,j=1, . . . ,k
(4)
n
∑
i=1
ˆyi ˆui =0
(5) ¯y= ˆβ0 + ˆβ1 ¯x1 +···+ ˆβk ¯xk
5 / 25

<!-- Page 7 -->
Partial-Effect Interpretation
• The predicted value ˆ︁Yi is:
ˆYi = ˆβ0 + ˆβ1Xi1 +···+ ˆβkXik
• ˆβ0 equals ˆYi whenX i1 =X i2 =···=X ik =0.
• Partial-effect (ceteris-paribus)interpretations:
∆ ˆY= ˆβ1∆X1 +···+ ˆβk∆Xk
=⇒∆ ˆY= ˆβ1∆X1 when∆X 2 =···=∆X k =0
• By keeping other factors fixed, MLR mimics the controlled
laboratory setting withnonexperimental (observational)
data.
6 / 25

<!-- Page 8 -->
Example. The estimated log wage regression model is
ˆ︂log(wage) =0.284
(0.104)
+0.092
(0.007)
educ+0.0041
(0.022)
exper+0.022
(0.003)
tenure
How to interpret ˆβ1 =0.092?
• Holdingexperandtenureconstant, an increase ineducby 1 year
increases predicted wages by0.092×100=9.2%.
• Holdingexperandtenureconstant, an increase ineducby 1 year
increases wage on average by9.2%.
7 / 25

<!-- Page 9 -->
Partialling-Out Interpretation
• Consider running the auxiliary regressions topartial outthe
effects ofX 2, . . . ,X k from bothX 1 andY:
Xi1 = ˆα0 + ˆα2Xi2 +···+ ˆαkXik⏞ ⏟⏟ ⏞
≡ ˆXi1
+ ˆri1⏞⏟⏟⏞
residual
Yi = ˆγ0 + ˆγ2Xi2 +···+ ˆγkXik⏞ ⏟⏟ ⏞
≡ ˆYi1
+ ˆei1⏞⏟⏟⏞
residual
• The MLR OLS estimate ˆβ1 (obtained from Slide 2) is
numericallyidentical to:
ˆβ1 =
n
∑
i=1
ˆri1Yi
n
∑
i=1
ˆr2
i1
=
n
∑
i=1
ˆri1 ˆei1
n
∑
i=1
ˆr2
i1
8 / 25

<!-- Page 10 -->
Goodness of Fit
R-squared (Coefficient of Determination)
R2 :=1−
n
∑
i=1
ˆu2
i
n
∑
i=1
(Yi− ¯Y)2
=
n
∑
i=1
( ˆYi− ¯Y)2
n
∑
i=1
(Yi− ¯Y)2
where the second equality follows if the intercept is contained.
• 0≤R 2≤1if the intercept is included.
• R2 can be negative if the intercept is excluded.
• R2 never decreases ifanyvariables are added. So it is not
appropriate to choose models based onR 2.
9 / 25

<!-- Page 11 -->
Adjusted R-squared
R
2
:=1− SSR/(n−k−1)
SST/(n−1) =1− n−1
n−k−1 (1−R 2)
• R
2
makes the adjustment according to the degrees of freedom.
• Insight. Ask↑,
Both SSR↓andn−k−1↓(“statistical cost”)
• R
2
will increase (decrease) if SSR decreases proportionally
more (less) thann−k−1decreases.
10 / 25

<!-- Page 12 -->
MLR Assumptions
• MLR.1: Linear in parameters:
Yi =β 0 +β 1Xi1 +···+β kXik +u i
• MLR.2: Random sample:(X i1, . . . ,X ik,Y i),i=1, . . . ,n
• MLR.3: No perfect multicollinearity:
• None ofX 1, . . . ,X k is constant.
• No linear relationship amongX 1, . . . ,X k.
• MLR.4: Zero conditional mean:
E[u|X 1,X 2,···,X k] =0
11 / 25

<!-- Page 13 -->
Unbiasedness of ˆβℓ
Theorem 3.1
Under MLR.1–4,E
[︁ ˆβℓ
]︁
=β ℓ,ℓ=0, 1, . . . ,k.
Proof.
We prove the unbiasedness of ˆβ1:
ˆβ1 = ∑n
i=1 ˆri1Yi
∑n
i=1 ˆr2
i1
MLR.1= ∑n
i=1 ˆri1(β 0 +β 1Xi1 +···+β kXik +u i)
∑n
i=1 ˆr2
i1
= ∑n
i=1 ˆri1(β 1Xi1 +u i)
∑n
i=1 ˆr2
i1
=⇒E[ ˆβ1|X] = ∑n
i=1 ˆri1(β 1Xi1 +E[u i|X])
∑n
i=1 ˆr2
i1
= ∑n
i=1 ˆri1(β 1( ˆXi1 + ˆri1))
∑n
i=1 ˆr2
i1
=β 1
whereE[u i|X] =E[u i|X i1, . . . ,X ik ] =0by MLR.2 and MLR.4 and
∑n
i=1 ˆri1 ˆXi1 =0. The desired result follows from the LIE.
12 / 25

<!-- Page 14 -->
Comparing SLR vs. MLR Coefficients
• The true regression model is
Y
(wages)
=β 0 +β 1 X1
(education)
+β 2 X2
(ability)
+u,E[u|X 1,X 2] =0
• Consider two estimated regression models:
Short Regression⏞ ⏟⏟ ⏞
under specification
: ˜Y= ˜β0 + ˜β1X1
Long Regression⏞ ⏟⏟ ⏞
correct specification
: ˆY= ˆβ0 + ˆβ1X1 + ˆβ2X2
• Note that ˆβ1 in the long regression is unbiased.
13 / 25

<!-- Page 15 -->
Relation Between ˜β1 and ˆβ1
˜β1 = ∑n
i=1(Xi1− ¯X1)Yi
∑n
i=1(Xi1− ¯X1)2
= ∑n
i=1(Xi1− ¯X1)( ˆβ0 + ˆβ1Xi1 + ˆβ2Xi2 + ˆui)
∑n
i=1(Xi1− ¯X1)2
= ˆβ1 + ˆβ2
∑n
i=1(Xi1− ¯X1)Xi2
∑n
i=1(Xi1− ¯X1)2
⏞ ⏟⏟ ⏞
= ˜δ1
+ ∑n
i=1(Xi1− ¯X1) ˆui
∑n
i=1(Xi1− ¯X1)2
⏞ ⏟⏟ ⏞
=0
= ˆβ1 + ˆβ2 ˜δ1
where ˜δ1 is the slope estimate from regressingX i2 onX i1.
14 / 25

<!-- Page 16 -->
Omitted Variable Bias (OVB)
• Cont’d:
E[ ˜β1|X] =β 1 +β 2 ˜δ1 =⇒E[ ˜β1] =β 1 +β 2δ1
providedE[ ˜δ1] =δ 1.
• There is no OVB if either:
• β2 =0:X 2 (ability) does not affectY(wages) or
• ˜δ1 =0:X 2 (ability) andX 1 (education) are uncorrelated in
the sample.
• OVB occurs if a relevant⏞ ⏟⏟ ⏞
β2̸=0
and correlated⏞ ⏟⏟ ⏞
δ1̸=0
(confounding)
variable is omitted.
15 / 25

<!-- Page 17 -->
Terminology Regarding Bias
• Upward bias:E[ ˜β1]>β 1 (positive bias)
• Downward bias:E[ ˜β1]<β 1 (negative bias)
• Bias toward zero:E[ ˜β1]closer to 0 thanβ 1
Table: Direction of effects of omittedX 2 on ˜β1
Corr(x1,x 2)>0=0<0
β2 >0Positive bias No bias Negative bias
β2 =0No bias No bias No bias
β2 <0Negative bias No bias Positive bias
16 / 25

<!-- Page 18 -->
Including Irrelevant Variables
• The true population model is
Y=β 0 +β 1X1 +u
• The over-specified model is
Y=β 0 +β 1X1 +β 2X2 +u
• What is the effect of includingX 2 whenβ 2 =0?
• No effects on unbiasedness:E[ ˆβ1] =β 1 andE[ ˆβ2] =β 2 =0.
• But including irrelevant variables may have undesirable effects
on Var( ˆβ1|X). Later on this.
17 / 25

<!-- Page 19 -->
The Variance of OLS Estimators
MLR.5
(Conditional) Homoskedasticity: Var(u|X 1, . . . ,X k) =σ 2.
Theorem 3.2
Take ˆβ1. Under MLR.1–MLR.5, conditional onX:
Var( ˆβ1) = σ2
∑n
i=1 ˆr2
i1
= σ2
SST1−SSE 1
= σ2
SST1(1−R 2
1)
where SST 1 = ∑n
i=1(Xi1− ¯X1)2, SSE 1, andR 2
1 are from the
auxiliary regression ofX 1 onX 2,X 3, . . . ,X k.
•Components of Var( ˆβ1)and the Variance Inflation Factor VIF j := 1
1−R2
j
≥1.
18 / 25

<!-- Page 20 -->
Estimation of Error Variance
• The error varianceσ 2 can be estimated by
ˆσ2 = 1
n−k−1
n
∑
i=1
ˆu2
i =⇒ ˆ︂Var( ˆβ1) = ˆσ2
SST1(1−R 2
1)
• Whyn−k−1?
Theorem 3.3
Under MLR.1–MLR.5,E[ ˆσ2] =σ 2.
• k+1restrictions on{ ˆui}n
i=1 from the OLS FOC’s:
n
∑
i=1
ˆui =0and
n
∑
i=1
Xij ˆui =0,j=1, 2, . . . ,k
• n−(k+1)is the degrees of freedom for MLR, the number of
observations (n) minus the number of parameters (k+1).
19 / 25

<!-- Page 21 -->
Standard Errors
• Thestandard error of regression (SER):
ˆσ=
√
ˆσ2 =
√︄
∑n
i=1 ˆu2
i
n−k−1
In general, SER decreases when adding useful covariates.
• Thestandard errorof ˆβj underhomoskedasticity:
se( ˆβj) =
√︂
ˆ︂Var( ˆβ1) = ˆσ√︂
SSTj(1−R 2
j )
• Components of se( ˆβj):
• Effects ofn, SST j,R 2
j (multicollinearity), andk.
20 / 25

<!-- Page 22 -->
Whether Or Not Controlling forX 2: Summary
Cov(X1,X 2) =0Cov(X 1,X 2)̸=0
β2 =0 ˜β1 unbiased & consistent ˜β1 unbiased & consistent
se( ˜β1)≈se( ˆβ1)se( ˜β1)<se( ˆβ1)
(Neutral control for bias (Neutral control for bias,
and precision) bad control for precision)
β2̸=0 ˜β1 unbiased & consistent ˜β1 biased & inconsistent
se( ˆβ1)<se( ˜β1)–
(Neutral control for bias, (Good control for OVB)
good control for precision)
21 / 25

<!-- Page 23 -->
Good Controls
Example. Evaluating a job training program implemented in 1997:
(1): ˆ︂earn98=10.61−2.05train,n=1130,R 2 =0.016
(2): ˆ︂earn98=4.67+2.41train+0.373earn96+0.363educ−0.181age
+2.48married,n=1130,R 2 =0.405
• ˆβ1 =−2.05in(1)maybe misleading due tononrandom
selectioninto participation.
• In(2), ˆβ1 =2.41: controlling for pre-programearn96,educ,
age, andmarriedchanges ˆβ1 remarkably:
train←pre-treatment variables⏞ ⏟⏟ ⏞
(confounders)
→earn98
22 / 25

<!-- Page 24 -->
Bad Controls
Example. Consider job training program evaluation:
earn98=β 0 +β 1train+β 2earn96+β 3educ+β 4age+β 5married+u
• It makes sense to control for pre-treatment variables to obtain
theceteris-paribuseffect oftrain.
• Should we hold fixed the post-treatmenthours98?
(1)train→hours98⏞ ⏟⏟ ⏞
(mediator)
→earn98
(2)train→hours98⏞ ⏟⏟ ⏞
(collider)
←u(motivation...)→earn98
Note. Trying to maximizeR 2 in MLR is one way that researchers
mistakenlyinclude bad controls.
23 / 25

<!-- Page 25 -->
Example. Consider the causal effect ofclasssize4onmath4:
math4=β 0 +β 1classsize4+β 2math3+β 3 log(income)
+β 4motheduc+β 5 f atheduc+u
• It makes sense to control for pre-treatment variables to obtain
theceteris-paribuseffect ofclasssize4.
• Adding post-treatmentscience4would make no sense because:
(1)classsize4→scicence4⏞ ⏟⏟ ⏞
(medicator)
→math4
(2)classsize4→science4⏞ ⏟⏟ ⏞
(collider)
←u(ability,motivation...)→math4
24 / 25

<!-- Page 26 -->
Efficiency of OLS
Theorem 3.4 Gauss-Markov Theorem
If MLR.1 – MLR.5 hold, OLS estimators ˆβ0, ˆβ1, . . . , ˆβk areBLUE
(Best Linear Unbiased Estimators); namely, conditional onX:
Var( ˆβj)≤Var( ˜βj)
for all linear unbiased estimators ˜βj =
n
∑
i=1
wijYi satisfying
E
[︁ ˜βj
]︁
=β j,j=0, 1, . . . ,k.
• Besthere is in the sense that OLS has the smallest variance.
• MLR.1–MLR.5 are called theGauss-Markov Assumptions.
• OLS is not BLUE when MLR.5 is violated (heteroskedasticity).
25 / 25

<!-- Page 27 -->
Supplemental Materials

<!-- Page 28 -->
Partialling-Out Interpretation
• Recall the OLS estimates minimize the MLR SSE:
( ˆβ0, ˆβ1, . . . , ˆβk) =arg min
b0,b1,...,b k
n
∑
i=1
(Yi−b 0−b 1Xi1−···−b kXik)2
• Consider running the auxiliary regressions topartial outthe
effects ofX 2, . . . ,X k from bothX 1 andY:
Xi1 = ˆα0 + ˆα2Xi2 +···+ ˆαkXik⏞ ⏟⏟ ⏞
≡ ˆXi1
+ ˆri1⏞⏟⏟⏞
residual
Yi = ˆγ0 + ˆγ2Xi2 +···+ ˆγkXik⏞ ⏟⏟ ⏞
≡ ˆYi1
+ ˆei1⏞⏟⏟⏞
residual
Note: We introduce auxiliary regressions only to develop the
partialling-out notion. They are is not required for empirical work.
2 / 4

<!-- Page 29 -->
• The OLS estimates satisfy the MLR FOC with respect tob 1:
∂SSE(b0, . . . ,b k)
∂b1
=
n
∑
i=1
Xi1
(︁
Yi− ˆβ0− ˆβ1Xi1− ˆβ2Xi2−···− ˆβkXik
)︁
=0
=⇒
n
∑
i=1
(︁ ˆXi1 + ˆri1
)︁(︁
Yi− ˆβ0− ˆβ1Xi1− ˆβ2Xi2−···− ˆβkXik
)︁
=0
=⇒
n
∑
i=1
ˆri1
(︁
Yi− ˆβ1Xi1
)︁
=0
=⇒
n
∑
i=1
ˆri1
(︁
Yi− ˆβ1 ˆri1
)︁
=0
∑n
i=1 ˆrit ˆYi1=0
⇐⇒
n
∑
i=1
ˆri1
⎛
⎜⎝Yi− ˆYi1⏞ ⏟⏟ ⏞
= ˆei1
− ˆβ1 ˆri1
⎞
⎟⎠ =0
• We find that ˆβ1 satisfies the FOC of regressingY i on ˆri1 (from
the left box), or ˆei1 on ˆri1 (from the right box), both with the
intercept excluded.
3 / 4

<!-- Page 30 -->
Frisch-Waugh(-Lovell)
Theorem
The OLS estimate ˆβj and residuals ˆui in the original MLR can
be equivalently obtained in the following algorithm:
• Step 1: RegressY i on all regressors other thanX ij.
Obtain residuals ˆeij.
• Step 2: RegressX j on all other regressors. Obtain
residuals ˆrij.
• Step 3: Regress ˆeij on ˆrij. Obtain OLS estimate ˆβj and
residuals ˆui.
4 / 4
