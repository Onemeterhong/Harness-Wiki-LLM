## Page 1

Introductory Econometrics I
Unit 9: Multiple Regression Analysis: Further Issues
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
December 10, 2026
0 / 17

---

## Page 2

Outline
Data Scaling and Beta Coeﬀicients (Using Standardized Variables)
More on Regression with Logs, Quadratics, and Interactions
Predicting Y When log(Y) is the Dependent Variable
Average Partial Effects and Inference
Control Or Not Control?
1 / 17

---

## Page 3

Effects of Data Scaling
• Maternal smoking (cigarettes/day) and birth weight (in oz):
(1) : bwghti = ˆβ0 + ˆβ1cigsi + ˆβ2 f aminci + ˆui
⇐⇒ (2) : bwghti /16| {z }
in lbs
= ˆβ0/16 + ˆβ1/16cigsi + ˆβ2/16 f aminci + ˆui /16
⇐⇒ (3) : bwghti = ˆβ0 + (20 ˆβ1) cigsi /20| {z }
in packs
+ ˆβ2 f aminci + ˆui
2 / 17

---

## Page 4

Changing Log Variables
• In a log(bwght) regression, rescaling bwght changes only the
intercept:
log(bwghti) = ˆβ0 + ˆβ1cigsi + ˆβ2 f aminci + ˆui
⇐⇒ log(bwghti/16) = ˆβ0 − log(16)| {z }
new intercept
+ ˆβ1cigsi + ˆβ2 f aminci + ˆui
• Similar for rescaling cig in log(cig):
log(bwghti) = ˆβ0 + ˆβ1 log(cigsi) + ˆβ2 f aminci + ˆui
⇐⇒ log(bwghti) = ˆβ0 + ˆβ1 log(20)| {z }
new intercept
+ ˆβ1 log(cigsi/20) + ˆβ2 f aminci
+ ˆui
3 / 17

---

## Page 5

Standardizing Variables
• Suppose the estimated regression model:
Yi = ˆβ0 +
k
∑
j=1
ˆβj Xij + ˆui and ¯Y = ˆβ0 +
k
∑
j=1
ˆβj ¯Xj
=⇒ (Yi − ¯Y) =
k
∑
j=1
ˆβj(Xij − ¯Xj) + ˆui
=⇒ (Yi − Y) ˆσy
| {z }
≡Zy (z-score of Y)
=
k
∑
j=1
ˆσxj
ˆσy
ˆβj
|{z}
≡ˆbj
(Xij − ¯Xj)
ˆσxj
| {z }
≡Zxj (z-score of Xj )
+ 1 ˆσy ˆui
|{z}
≡ ˜ui
• Interpretation: Holding other regressors fixed, a one-SD
increase in Xj is associated with ˆbj-SD change in mean Y.
• ˆbj for j = 1, . . . , k are traditionally called standardized or
beta coeﬀicients. These ˆbj’s allow comparisons across
regressors on a common scale.
4 / 17

---

## Page 6

Example: Effects of Pollution on Housing Prices
• The level-level population model is
price = β0 + β1nox + β2crime + β3rooms + β4dist + β5stratio + u
• The estimated standardized regression is
ˆzprice = −0.340 znox − 0.143 zcrime + 0.514 zrooms
− 0.235 zdist − 0.270 zstratio
• nox has a larger standardized effect than crime does. room
has the largest standardized effect.
• Coeﬀicients and standard error change, while t statistics, R2,
p-values do not.
• Use unstandardized variables for the effects on the dollar
value of house prices.
5 / 17

---

## Page 7

Approximating %∆Y vs. Exact %∆Y
• Review Slides 16–19 of Unit 1.
• Consider the estimated model:
ˆlog(price) = 9.23 − 0.718 log(nox) + 0.306 rooms
%∆ˆprice
∆rooms
{
≈ 100 × ˆ∆ log(price) = 100 × 0.306 = 30.6%
= [exp(0.306) − 1] × 100 = 35.8%
• The approximation to %∆ˆprice is inaccurate when⏐⏐⏐∆ ˆlog(price) ⏐⏐⏐ > 0.3.
• Read Section 6-2a on your own for rules of thumb in applied
work, taking levels or logs, and limitations of logs.
6 / 17

---

## Page 8

Predicting Y When log(Y) is the Dependent Variable
• Given the fitted regression model:
ˆlog(Y) = ˆβ0 + ˆβ1 X1 + · · · + ˆβk Xk
simply exponentiating the predicted log value
ˆY = exp( ˆlog(Y))
generally underestimates E[Y | X1, . . . , Xk].
7 / 17

---

## Page 9

• Suppose the log model satisfies MLR.1–6. Then
log(Y) | X ∼ N(β0 + β1 X1 + · · · + βk Xk, σ2)
=⇒ Y | X is a lognormal random variable.∗
=⇒ E[Y | X] = exp(σ2/2) exp(β0 + β1 X1 + · · · + βk Xk)
=⇒ ˆY = exp( ˆσ2/2)| {z }
>exp(0)=1
exp( ˆβ0 + ˆβ1 X1 + · · · + ˆβk Xk)
> exp( ˆlog(Y))
Note ∗:
• log(Y) ∼ N(µ, σ2) =⇒ Y ∼ LN(µ, σ2) and E[Y | X] = exp(µ + σ2/2).
• A lognormal random variable is the exponential (instead of the logarithm)
of a normal variable: Y = exp(log(Y)) ∼ exp(N(µ, σ2)) ≡ LN(µ, σ2).
8 / 17

---

## Page 10

• Denote X ≡ (X1, . . . , Xk)′.
• Consider the log regression:
log(Y) = β0 + β1 X1 + · · · + βk Xk + u
Y = exp(u) exp(β0 + β1 X1 + · · · + βk Xk)
=⇒ E[Y | X] = E[exp(u) | X] exp(β0 + β1 X1 + · · · + βk Xk)
=⇒ E[Y | X] = E[exp(u)]| {z }
>exp(E[u])=1
exp(β0 + β1 X1 + · · · + βk Xk) (assuming u⊥⊥X )
• As a result, we can predict Y as
(#) ˆYi =
(
1
n
n
∑
i=1
exp( ˆui)
)
exp( ˆβ0 + ˆβ1 Xi1 + · · · + ˆβk Xik)
9 / 17

---

## Page 11

Example 6.7: Predicting CEO Salaries
• The estimated equation using CEOSAL2 is
ˆlog(salary) = 4.504
(0.257)
+ 0.163
(0.039)
log(sales) + 0.109
(0.050)
log(mktval) + 0.0117
(0.053)
ceoten
n = 177, R2 = 0.318
• The naive predicted salary for sales = 5000, mktval = 10000,
and ceoten = 10 is
exp( ˆlog(salary)) = exp ( 4.504 + 0.163 · log(5000) + 0.109 · log(10000) + 0.0117 · 10 )
≈ 1110.983
• The predicted salary using (#) is 1262.077.
10 / 17

---

## Page 12

Regression with Quadratics
• The model is
log(wage) = β0 + β1exper + β2exper2 + u
=⇒ ∂E[log(wage) | exper] ∂exper = β1 + 2β2exper
• The partial effect of exper depends on the level of exper.
• Increasing or decreasing effects (depending on the sign of β2).
• If β2 ̸= 0, then we can solve for exper:
β1 + 2β2exper∗ = 0 =⇒ exper∗ = − β1 2β2 (the turning point)
• The necessary conditions for exper∗ > 0 and exper∗ being the
maximizer of the wage profile are β1 > 0 and β2 < 0.
11 / 17

---

## Page 13

Regressions with Interactions
Possible Interacted Regressors:
Dummy × Dummy, Dummy × Continuous, Continuous × Continuous
• Are returns to eduction different for urban/rural residents?
• We can answer this question by interacting a dummy urban
and educ:
log(wage) =β0 + β1educ + β2exper + β3tenure
+ β4urban + β4urban × educ + u
• Then the RTE estimate depends on urban:
∂ ˆlog(wage)
∂educ = ˆβ1 + ˆβ4urban
12 / 17

---

## Page 14

• Interacting age with educ:
log(wage) = β0 + β1educ + β2educ × age + β3 age + β4exper + u
=⇒ ∂E[log(wage) | educ, age, exper] ∂educ = β1 + β2 age
• Interaction effects: the RTE depends on the level of age and
vice versa.
• If β2 > 0, then higher age increases returns to education.
• If β2 < 0, then higher age decreases returns to education.
• Whether or not β2 = 0 is something we can easily test.
13 / 17

---

## Page 15

Average Partial Effects
• With the interaction educ × age included, the estimated
partial effect of educ is individual-specific:
ˆRTEi = ˆβ1 + ˆβ2 agei
• At what value of age should we evaluate when computing
return to education?
• One popular summary measure is the average partial effect
(APE):
Estimated APEeduc = 1 n n ∑ i=1 ˆRTEi = ˆβ1 + ˆβ2age
where age = 1 n ∑n i=1 agei.
14 / 17

---

## Page 16

Testing APE
• How can we tell the estimated APE is statistically different
from zero?
H0 : APEeduc = 0 against H1 : APEeduc ̸= 0
• We need se (ˆAPEeduc ) = se ( ˆβ1 + ˆβ2age ) :
se
( ˆβ1 + ˆβ2age ) = √ ˆVar ( ˆβ1 ) + age2 ˆVar ( ˆβ2 ) + 2ageˆCov ( ˆβ1, ˆβ2 )
• The associated t statistic is
t statistic =
ˆAPEeduc − 0
se
(ˆAPEeduc ) =
ˆβ1 + ˆβ2age
se
( ˆβ1 + ˆβ2age )
15 / 17

---

## Page 17

• Alternatively, we can run the following regression:
log(wage) = α0 + α1 educ + α2 educ × (age − age)
+ α3 age + α4 exper + u
• Under this specification, the estimated return to education is
ˆRTEi = ˆα1 + ˆα2(agei − age)
• ˆα1 is the estimated return to education evaluated at
agei = age, i.e.,
ˆα1 = ˆAPEeduc
16 / 17

---

## Page 18

Controlling for Too Many Factors
• Control for variables that should not be controlled for.
• Review good controls and bad controls in Unit 5.
• Example. Assess how state beer taxes affect traﬀic fatalities:
state beer tax ↑ =⇒ alcohol consumption & drunk driving ↓ =⇒ traﬀic fatalities ↓
Should alcohol consumption be controlled for?
• Example. Assess how beer prices affect consumption:
beerconi = β0 + β1 pricec|{z}
average county
beer price
+ β2 agei + β3 educi + . . .| {z }
individual characteristics
+ui
Should individual characteristics be controlled for?
17 / 17