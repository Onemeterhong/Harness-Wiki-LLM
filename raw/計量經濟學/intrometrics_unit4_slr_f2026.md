<!-- Page 1 -->
Introductory Econometrics I
Unit 4: Simple Regression Models
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
October 8, 2026
0 / 23

<!-- Page 2 -->
Outline
Deriving OLS Estimates and their Algebraic Properties
Goodness of Fit
Incorporating Non-linearities
Assumptions SLR.1 – SLR.5
Expected Values and Variance of OLS estimators
1 / 23

<!-- Page 3 -->
Simple Regression Model
• The simple (linear) regression model ofYonXis
Y=β 0 +β 1X+u
• Terminology for simple regression:
Y X
Dependent variable Independent variable
Explained variable Explanatory variable
Response variable Control variable
Predicted variable Predictor variable
Regressand Regressor
Outcome variable Treatment (or policy), controls or covariates
Label (ML) Feature (ML)
• uis theerror term (disturbance), contains everything
(observed or unobserved) that we don’t control for.
• β0 andβ 1 are theinterceptand theslope parameters,
respectively.
2 / 23

<!-- Page 4 -->
Deriving OLS Estimators ˆβ0 and ˆβ1
• The idea: Fit a line through the sample points such that the
sum of squared residualsis as small as possible:
3 / 23

<!-- Page 5 -->
Cont’d
• OLS chooses ˆβ0 and ˆβ1 to minimize the sum of squared errors
(SSE):
( ˆβ0, ˆβ1) =arg min
b0,b1
n
∑
i=1
(Yi−b 0−b 1Xi)2
⏞ ⏟⏟ ⏞
SSE(b0,b1)
• Solve the first-order conditions (F.O.C.) forb 0 andb 1:
∂
∂b0
SSE(b0,b 1) =0
∂
∂b1
SSE(b0,b 1) =0
4 / 23

<!-- Page 6 -->
Cont’d
• The F.O.C.’s are
∂
∂b0
SSE(b0,b 1) =
n
∑
i=1
−2(Yi−b 0−b 1Xi) =0
=⇒(1): 1
n
n
∑
i=1
(Yi− ˆβ0− ˆβ1Xi) =0
=⇒ ¯Y= ˆβ0 + ˆβ1 ¯X(∗)
=⇒ ˆβ0 = ¯Y− ˆβ1 ¯X
5 / 23

<!-- Page 7 -->
Cont’d
∂
∂b1
SSE(b0,b 1) =
n
∑
i=1
−2Xi(Yi−b 0−b 1Xi) =0
=⇒(2): 1
n
n
∑
i=1
Xi(Yi− ˆβ0− ˆβ1Xi) =0
• Plugging ˆβ0 = ¯Y− ˆβ1 ¯Xinto(2)yields:
SLR slope estimate
ˆβ1 = ∑n
i=1(Xi− ¯X)(Yi− ¯Y)
∑n
i=1(Xi− ¯X)2 = ∑n
i=1(Xi− ¯X)Yi
∑n
i=1(Xi− ¯X)2
6 / 23

<!-- Page 8 -->
Fitted Values and Residuals
• Given the OLS estimates ˆβ0 and ˆβ1, thefitted valueforY i
whenX=X i is
ˆYi = ˆβ0 + ˆβ1Xi
• Theresidualis
ˆui =Y i− ˆYi =Y i−( ˆβ0 + ˆβ1Xi)
which is an estimate of theerror termu i.
• Theerror termsu i and theresiduals ˆui are different
quantities.
7 / 23

<!-- Page 9 -->
Algebraic Properties of OLS Estimates
1.
n
∑
i=1
ˆui =0⇐FOC (1): ifβ 0 is included
2.
n
∑
i=1
xi ˆui =0(orx·ˆu=0)⇐FOC (2)
wherex= (x 1, . . . ,x n)′ andˆu= ( ˆu1, . . . , ˆun)′.
3.
n
∑
i=1
yi =
n
∑
i=1
ˆyi ⇐ ˆui =y i− ˆyi and 1.
4.
n
∑
i=1
ˆyi ˆui =
n
∑
i=1
( ˆβ0 + ˆβ1xi) ˆui
1. + 2.=0
5. The point( ¯x, ¯y)is always on the OLS regression line.
⇐(∗)
8 / 23

<!-- Page 10 -->
Goodness of Fit
• Total sum of squares (SST) is decomposed into:
n
∑
i=1
(Yi− ¯Y)2
⏞ ⏟⏟ ⏞
SST
=
n
∑
i=1
(Yi− ˆYi + ˆYi− ¯Y)2
=
n
∑
i=1
( ˆYi− ¯Y)2
⏞ ⏟⏟ ⏞
SSE: Explained
Sum of Sqaures
+
n
∑
i=1
ˆu2
i
⏞⏟⏟⏞
SSR: Residual
Sum of Squares
+2
n
∑
i=1
( ˆYi− ¯Y) ˆui
⏞ ⏟⏟ ⏞
=0if the intercept
is included
SSE measures the sample variation in ˆYi explained byX i.
• TheR-squared(thecoefficient of determination) is:
R2 =1− SSR
SST = SSE
SST and0≤R 2≤1
• Interpretation:100×R 2 is the percentage of thesample
varianceinYthat is explained byX.
9 / 23

<!-- Page 11 -->
• Example. In the CEO salary regression,
ˆ︂salary=963.191+18.501roe
n=209,R 2 =0.0132
• The firm’s return on equity explains only about 1.3% of the
variation in salaries.
• LowR 2 are not uncommon in social sciences, especially for
cross-sectional analysis using micro data.
• LowR 2 does not necessarily mean OLS estimates are useless.
R2 is a measure of in-sample fit; a high(er)R 2 ̸=⇒unbiasedness
or consistency, a better model, better prediction, or causality
10 / 23

<!-- Page 12 -->
Incorporating Non-linearities
• The “linear” regression model
Y=β 0 +β 1X+u
islinear in parametersβ 0 andβ 1.
• Using logarithm ofY,X, or both allows us to incorporate
non-linearrelationships in linear regression models.
• The interpretation ofβ 1 depends on model specifications:
Linear Model Specifications Interpretation ofβ 1
Level-Levely x∆y=β 1∆x
Level-Logylog(x)∆y= (β 1/100)%∆x
Log-Levellog(y)x%∆y= (100β 1)∆x
Log-Loglog(y)log(x)%∆y=β 1%∆x
11 / 23

<!-- Page 13 -->
SLR Assumptions
We need SLR assumptions to discuss statistical properties of OLS
estimators.
• SLR.1:Linear in parameters:
Y=β 0 +β 1X+uwithE[u] =0
• SLR.2:Random sampling{(X i,Y i):i=1, 2, . . . ,n}is a
random sample following the population model:
Yi =β 0 +β 1Xi +u i,i=1, . . . ,n
• SLR.3:Sample variation inX i:
n
∑
i=1
(Xi− ¯X)2 >0
12 / 23

<!-- Page 14 -->
• SLR.4: Zero conditional mean:
E[u|X] =E[u] =0(key assumption)
=⇒Cov(X,u) =E[Xu] =0
• SLR.1 & SLR.4imply
E[Y|X] =β 0 +β 1X
• E[Y|X=x]is called thepopulation (mean) regression
function (PRF)or theconditional expectation function
(CEF).
• The CEF tells us how theaveragevalue ofYchanges withX.
13 / 23

<!-- Page 15 -->
OLS as Methods of Moment (MM)
• Assumption SLR.4:E[u|X] =0implies the following
population momentconditions:
E[u] =E[Y−β 0−β 1X] =0
E[Xu] =E[X(Y−β 0−β 1X)] =0
• The idea: Find( ˆβ0, ˆβ1)by setting the respectivesample
momentsto 0:
1
n
n
∑
i=1
ˆui = 1
n
n
∑
i=1
(Yi− ˆβ0− ˆβ1Xi) =0
1
n
n
∑
i=1
Xi ˆui = 1
n
n
∑
i=1
Xi(Yi− ˆβ0− ˆβ1Xi) =0
14 / 23

<!-- Page 16 -->
IsE[u|X] =E[u] =0Likely?
Example.
grade=β 0 +β 1 Attend+u
wage=β 0 +β 1educ+u
• ucontains all the variables, other thanX, that determineY.
• SLR.4 requires:
E[u|Attend=32] =E[u|Attend=10]
E[u|educ=16] =E[u|educ=12]
15 / 23

<!-- Page 17 -->
Unbiasedness of ˆβ1
• ˆβ1 is an unbiased estimator ofβ 1 ifE
[︁ ˆβ1
]︁
=β 1.
• Recall Assumptions SLR.1–SLR.4.
• Rewrite ˆβ1 as:
ˆβ1 = ∑n
i=1(Xi− ¯X)(Yi− ¯Y)
∑n
i=1(Xi− ¯X)2 = ∑n
i=1(Xi− ¯X)Yi
∑n
i=1(Xi− ¯X)2
= ∑n
i=1(Xi− ¯X)(β 0 +β 1Xi +u i)
∑n
i=1(Xi− ¯X)2
=β 1 + ∑n
i=1(Xi− ¯X)u i
∑n
i=1(Xi− ¯X)2
16 / 23

<!-- Page 18 -->
• Take conditional expectation of both sides onX 1, . . . ,X n:
E[ ˆβ1|X 1, . . . ,X n] =β 1 + ∑n
i=1(Xi− ¯X)E[u i|X 1, . . . ,X n]
∑n
i=1(Xi− ¯X)2
=β 1
where the last equality follows from
E[ui|X 1, . . . ,X i, . . . ,X n] i.=E[u i|X i] =0∀i
i.d.: The functional form ofE[u i|X i =x]is the same acrossi, but its value
can depend onx. SLR.4 rules out such dependence onx.
17 / 23

<!-- Page 19 -->
Variance of ˆβ1
• How far can we expect ˆβ1 to be away fromβ 1?
• This is about the spread in the sampling distribution of ˆβ1.
• SLR.5: (Conditional) Homoskedasticity:
Var(u|X) =σ 2
• Var(u|X)is common acrossX. Same as Var(Y|X) =σ 2.
• uisheteroskedastic(or non-constant variance) if Var(u|X)
depends onX.
• Homoskedasticityshould be viewed as theexceptionrather
than therule.
Question. Does heteroskedasticity impact unbiasedness of ˆβ1?
18 / 23

<!-- Page 20 -->
Heteroskedasticty in a Wage Equation
Example.
wage=β 0 +β 1 educ+u
E[u|educ] =0⇐⇒E[wage|educ] =β 0 +β 1 educ
Var(u|educ) =σ 2 ⇐⇒Var(wage|educ) =σ 2
• Var(wage|educ) =σ 2 may not be realistic:
• More-educated are likely to have a wider variety of interest and
job opportunities=⇒more wage variability
• Low-educated are likely to have fewer opportunities and often
must work at the minimum wage=⇒less wage variability
19 / 23

<!-- Page 21 -->
20 / 23

<!-- Page 22 -->
Variance of ˆβ1
• Under SLR.1 – SLR.5, we have:
Var( ˆβ1|X 1, . . . ,X n)⏞ ⏟⏟ ⏞
≡Var( ˆβ1)conditional onX 1,...,X n
= σ2
n
∑
i=1
(Xi− ¯X)2
= σ2
SSTX
Discussions:
• How do (1) theerror variance, (2)variability inX, and (3)
thesample sizenaffect Var( ˆβ1)?
• Does Var( ˆβ1)→0asn→∞?
• σ2 is unknown. How can we estimate Var( ˆβ1)?
21 / 23

<!-- Page 23 -->
Estimating the Error Varianceσ 2
• The error varianceσ 2 can be estimated by
ˆσ2 = 1
n−2
n
∑
i=1
ˆu2
i
• ˆσis called thestandard error of regression (SER).
• Whyn−2?=⇒E[ ˆσ2] =σ 2 (Theorem 2.3)
• There are two restrictions imposed on ˆui:
OLS FOC’s:
n
∑
i=1
ˆui =0and
n
∑
i=1
Xi ˆui =0
22 / 23

<!-- Page 24 -->
Standard Error of ˆβ1
• The estimated variance and standard error of ˆβ1 are:
ˆ︂Var( ˆβ1) = ˆσ2
n
∑
i=1
(Xi− ¯X)2
se( ˆβ1) =
√︂
ˆ︂Var( ˆβ1) = ˆσ√︄
n
∑
i=1
(Xi− ¯X)2
Note. These formulas are invalid under heteroskedasticity.
• se( ˆβ1)gives us an idea of how precise ˆβ1 is, which plays a
central role in statistical inference in econometrics.
23 / 23
