## Page 1

Introductory Econometrics I
Unit 10: Multiple Regression Analysis with Qualitative
Information
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
December 16, 2026
0 / 16

---

## Page 2

Outline
Introduction to Dummy Variables (Binary Zero-One Variables)
Dummy Independent Variables: Exogenous and Choice Dummy
Variables
Dummy Dependent Variables
Dummy Variables for Multiple Categories
Dummy Variables for Ordinal Information
Testing Regression Models Across Groups and the Chow Test
Dummy Dependent Variable: Linear Probability Models (LPM)
1 / 16

---

## Page 3

Dummy Variables
• Some qualitative (or categorical) variables are binary:
• Female or male
• Urban or rural areas
• Computer ownership (yes/no)
• Labor force participation (yes/no)...
• To capture binary information, we can define a binary
variable, a zero-one variable to represent a category:
Xi =
{︄
1 if observation i is female
0 otherwise
• Such variables are commonly called dummy variables in
econometrics.
2 / 16

---

## Page 4

Types of Dummy Variables
• Dummy independent variables
• Exogenous dummy variables: E[u | D, X] = 0
• E.g. race, gender, region, state, county, city, industry, year...
• Choice dummy variables: E[u | D, X] ̸= 0 =⇒ endogeneity
• E.g. treatment/policy variables, attending a public or private
university, participating in a job training program...
• Dummy dependent variable
• E.g. labor force participation, college enrollment, export
decision, loan default...
• Linear binary response model (BRM): linear probability
models (LPM)
• Nonlinear BRM: Probit and logit models (Chapter 17).
3 / 16

---

## Page 5

Gender Wage Gaps: Intercepts and Slopes
Consider a log wage regression with f emale, educ, and their interaction:
log(wage) = β0 + δ0 f emale + β1educ + δ1 f emale · educ + · · · + u
where f emale = 1 for women and 0 for men.
• Parallel lines: the gender log-wage gap is δ0
• How to interpret ˆ︁δ0 = −0.297? (Slide 6)
• Allowing for different intercepts and slopes.
• H0 : δ0 = 0: equal intercepts (gap at educ = 0).
• H0 : δ1 = 0: equal education slopes.
• H0 : δ0 = δ1 = 0: equal lines (joint F test).
4 / 16

---

## Page 6

Dummy Variable Trap
• The dummy variable trap arises if
y = β0 + β1 f emale + β2male + u, where
f emale =
{︄
1 for female
0 for male , male =
{︄
1 for male
0 for female
leading to perfect multicollinearity: 1 = f emale + male.
• Avoid this problem by
• Excluding one of the dummy variables as the reference, base,
or benchmark group; i.e., the group against which
comparisons are made.
• Or excluding the intercept (though less common).
5 / 16

---

## Page 7

Interpreting Coefficients on Dummy Variables for log(Y)
ˆ︂log(wage) = 0.417 − 0.297 f emale⏞ ⏟⏟ ⏞
=1−male
+ · · · = 0.12 + 0.297male + · · ·
• ˆ︁β f emale = −0.297 (female relative to male):
(︂
ˆ︂log(wageF ) − ˆ︂log(wageM )
)︂
= −0.297 ≈ ˆ︁wageF − ˆ︁wageM
ˆ︁wageM
= e−0.297 − 1 = −0.257
• ˆ︁βmale = 0.297 (male relative to female):
(︂
ˆ︂log(wageM ) − ˆ︂log(wageF )
)︂
= 0.297 ≈ ˆ︁wageM − ˆ︁wageF
ˆ︁wageF
= e0.297 − 1 = 0.346
• Holding other factors fixed, womenmen earn about 29.7% lessmore than menwomen on
average.
• The approximate %∆wage is symmetric, whereas the exact change is not.
• It makes sense to report: “The gender wage gap is about 29.7%, holding
other factors fixed,” without specifying a base group.
6 / 16

---

## Page 8

Using Dummy Variables for Multiple Categories
(1) log(wage) = β0 + β1
(︁married
male
)︁
+ β2
(︂
married
f emale
)︂
+ β3
(︂single
f emale
)︂
+ u
(2) log(wage) = α0 + α1 f emale + α2married + α3 f emale × married + u
where all explanatory variables are dummy variables.
• Coefficient interpretation:
(1) Single Married (2) Single Married
Men β0 β0 + β1 men α0 α0 + α2
Women β0 + β3 β0 + β2 women α0 + α1 α0 + α1 + α2 + α3
- Marriage differentials (married − single)
Men: β1 α2
Women: β2 − β3 α2 + α3
- Gender differentials (women − male)
Married: β2 − β1 α1 + α3
Single: β3 α1
• How to interpret α3?
7 / 16

---

## Page 9

Models (1) vs. (2)
• Use (1) to test wage differentials (or gaps) relative to the base
group.
• For married versus single men (the reference group), test
H0 : β1 = 0 against H1 : β1 ̸= 0.
• Use (2) to test whether the gender wage gap varies by marital
status (or vice versa):
• Gender differential: α1 + α3 · married
• Marriage differential: α2 + α3 · f emale
In either case, test H0 : α3 = 0 against H1 : α3 ̸= 0.
8 / 16

---

## Page 10

Wage Differential Estimates
(1) ˆ︂log(wage) = 0.321
(0.100)
+ 0.213
(0.055)
(︁married
male
)︁
− 0.198
(0.058)
(︂
married
f emale
)︂
− 0.110
(0.056)
(︂single
f emale
)︂
+ · · ·
(2) ˆ︂log(wage) = 0.321
(0.100)
− 0.110
(0.056)
f emale + 0.213
(0.055)
married − 0.301
(0.072)
f emale × married + · · ·
where all explanatory variables are dummy variables.
(1) (2)
Wage differentials (relative to single men whose log(wage) = 0.321)
• Married men 0.213 0.213
• Married women −0.198 −0.110 + 0.213 − 0.301
• Single women −0.110 −0.110
Gender differentials (female − male)
• Married −0.198 − 0.213 −0.110 − 0.301
• Single −0.110 −0.110
Marriage differentials (married − single)
• Men 0.213 0.213
• Women −0.198 − (−0.110) 0.213 − 0.301
9 / 16

---

## Page 11

Incorporating Ordinal Information
• Consider a regression for municipal bound interest rate:
MBR⏞ ⏟⏟ ⏞
municipal bond interest rate
= β0 + β1 CR⏞⏟⏟⏞
city credit rating
+ · · · + u
where CR ∈ {0, 1, 2, 3, 4} is ordinal, from worst to best.
• A more flexible model that allows for different CR effects is:
MBR = β0 + δ1CR1 + δ2CR2 + δ3CR3 + δ4CR4 + · · · + u
CRk =
{︄
1 CR = level k
0 otherwise , k = 1, 2, 3, 4
(︁CR=0 as the
base group
)︁
• How would you test the hypothesis that CR has noconstant effect
on MBR?
10 / 16

---

## Page 12

Testing Regression Models Across Groups
• Consider a college GPA model for college athletes:
cumgpa = β0 + β1sat + β2hsperc + β3tothrs + u
• How to test whether any intercepts or slopes differ by gender?
• We must allow an unrestricted model:
cumgpa = β0 + δ0 f emale + β1sat + δ1 f emale · sat + β2hsperc
+ δ2 f emale · hsperc + β3tothrs + δ3tothrs · f emale + u
• The null hypothesis and the test statistic are
H0 : δ0 = δ1 = δ2 = δ3 = 0
F statistic = (SSRr − SSRur )/4 SSrur /(n − 8) ∼ F4,n−8
11 / 16

---

## Page 13

The Linear Probability Model (LPM)
• Let Y be binary and X ≡ (1, X1, . . . , Xk)′.
Y = β0 + β1 X1 + ... + βk Xk⏞ ⏟⏟ ⏞
E[Y|X]=Pr(Y=1|X)=X′ β
+u, E[u | X] = 0
• LPM is useful and often applied in economics because it is
easy to estimate (by OLS) and interpret.
∂E[Y | X]
∂X1
= ∂Pr(Y = 1 | X) ∂X1 = β1
• The predicted (conditional) probability for observation i is
ˆ︁E[Yi | Xi] = ˆ︁Pr(Yi = 1 | Xi) = ˆβ0 + ˆβ1 Xi1 + · · · + ˆβk Xik
which may fall outside [0, 1]. (A little embarrassing!)
12 / 16

---

## Page 14

Other Shortcomings of LPM
• LPM is inherently heterskedastic:
Var(u | X) = Var(Y | X) = E[Y2 | X] − E[Y | X]2
= E[Y | X] − E[Y | X]2
= E[Y | X](1 − E[Y | X])
= (X′ β)(1 − X′ β)
which depends on X1, . . . , Xk in general.
• So LPM violates MLR.5 =⇒ OLS standard errors are invalid.
• Remedy:
• Use WLS using weights 1√ ˆ︁hi , where ˆ︁hi = ˆ︁Yi (1 − ˆ︁Yi ) but ˆ︁Yi
may fall outside (0, 1).
• Heteroskedasticity-robust standard errors
13 / 16

---

## Page 15

Married Women’s Labor Force Participation (LFP)
• Example. Using the MROZ data set,
ˆ︃inl f = 0.586
(0.154)
− 0.0034
(0.0014)
nwi f einc + 0.038
(0.007)
educ + 0.039
(0.006)
exper
− 0.0006
(0.00018)
exper2 − 0.016
(0.002)
age − 0.262
(0.034)
kidslt6 + 0.013
(0.013)
kidsge6
n = 753, R2 = 0.264
where inl f is binary LFP (“in the labor force”).
• ˆβeduc = 0.038: Everything else held constant, another year of
education increases the LFP probability by 0.038 (3.8%).
14 / 16

---

## Page 16

• ˆβnwi f einc = 0.0034:
• If ∆nwi f einc = 10 ($10, 000 in 1975 dollars), the LFP
probability falls by 3.4% (which is not an especially large
effect).
• ˆβexper = 0.039 and ˆβexper2 = −0.0006:
• Holding other factors fixed,
ˆ︂PEexper = ˆβexper + 2 ˆβexper2 · exper = 0.039 − 0.0012 exper
• The diminishing effect of exper on LFP probability
• ˆ︂PEexper = 0 at exper = 32.5, which is high-level experience:
only 13 of the 753 women have 32+ years of experience.
• Unlike ˆβkidsge6 = 0.013, ˆβkidslt6 = −0.262 has a huge effect on LFP
probability.
• Predicted LFP probabilities fall outside [0, 1] for 33 of the 753 women.
• See Wooldridge pp. 250–252 for a more detailed discussion.
15 / 16

---

## Page 17

Labor Force Participation and Education
• Holding fixed at nwi f einc = 50, exper = 5, age = 30, and kidsge6 = 0,
ˆ︁Pr
(︂
inl f = 1 | educ, nwi f einc=50, exper=5, age=30, kidsge6=0, kidslt6 )︂ = {︄ −0.146 + 0.038 educ for kidslt6 = 1 0.116 + 0.038 educ for kidslt6 = 0
Note: The observed education range is 5–17 years. This graph illustrates that the range of predicted probabilities
depends on the values at which the other explanatory variables are held fixed. 16 / 16