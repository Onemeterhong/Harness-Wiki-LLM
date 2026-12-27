# Page 1
Introductory Econometrics I
Unit 3: Review of Fundamentals of Mathematical Statistics
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
September 24, 2026
0 / 45

# Page 2
Outline
Wooldridge Math Refresher C
• Populations, Parameters, Random Sampling, Statistics,
Estimators
• Finite-sample and Asymptotic (Large-sample) Properties of
Estimators
• Bias, variance and MSE
• Consistency (LLN) and asymptotic normality (CLT)
• Statistical Inference
• Fundamental Ideas: sampling distributions and standard errors
• Interval Estimation and Confidence Intervals
• Hypothesis Testing, Statistical Significance andp-Values, and
Economic Significance
1 / 45

# Page 3
Sampling Settings
• LetY∼f(y;θ)be a random variable representing the
population(e.g. all working adults in the US).
Random Sample
Y1,Y 2, ...,Yn is arandom samplefromf(y;θ)if
• Yi for alliare allindependent
• EachY i has anidenticaldistributionf(y;θ)
• Notation:Y 1,Y 2, ...,Yn
i.i.d.∼f(y;θ)
• i.i.d.: independently and identically distributed
• Arandom sampleof sizenfrom a populationf(orF)
consists ofni.i.d. random variables drawn fromf(orF).
• Data: arealization(y 1,y 2, ...,y n)of the random sample
(Y1,Y 2, ...,Yn)from population.
2 / 45

# Page 4
Statistics
Definition
Astatisticis a real-valued function of therandom sample, and
hence arandom variable:
W=h(Y 1,Y 2, . . . ,Yn)
• Example.
The sample average: Y= Y1 +Y 2 +···+Y n
n = 1
n
n
∑
i=1
Yi
The sample variance:S 2 = 1
n−1
n
∑
i=1
(Yi− Y)2
• Theobservedvalues ofW(e.g. YandS 2) is denoted
w=h(y 1,y 2, . . . ,y n)(e.g. yands 2).
3 / 45

# Page 5
Estimators and Estimates
• Anestimatoris astatisticfor a givenparameter.
• We turn astatisticto anestimatorby adding which target
parameterθwe want to estimate.
• Apoint estimateis actual numerical number that is the
realization of theestimatorgiven the data at hand.
Example. Yis a statistic. Yis an estimator of the population
meanµ. yis a (point) estimate ofµ.
• Interval estimatorsandinterval estimates.
4 / 45

# Page 6
Remarks on Notation
• Distinguishing between anestimatorand anestimateis
important for understanding various concepts in estimation
and hypothesis testing.
• We use a simpler convention that is widely used in
econometrics.
• Ifθ(orβ,σ 2) is a population parameter, ˆθ(or ˆβ, ˆσ2) is used
to denotebothan estimator and an estimate.
• When comparing two estimators of the sameθ, we may use ˆθ
and ˜θ.
5 / 45

# Page 7
Estimator ˆθvs. Estimate ˆθ
• The confusion of using ˆθto denotebothshould be minimal
once you have a good understanding of probability and
statistics.
• We view ˆθas anestimatorif we are discussing statistical
properties of ˆθ(such as unbiasedness and consistency).
• ˆθ=1.73is viewed as apoint estimatefrom a given sample
of data.
6 / 45

# Page 8
Finite-Sample Properties of Estimators
• Unbiasednessandefficiencyare finite-sample properties.
Definition
• An estimator ˆθofθis anunbiasedestimator if:
E
[︁ ˆθ
]︁
=θ
• Thebiasof a biased estimator is defined as:
Bias
[︁ ˆθ
]︁
=E
[︁ ˆθ
]︁
−θ
Remark.
• Unbiasedness is a good property, but good estimators need not be
unbiased. In some cases, an unbiased estimator may not even exist.
• A slight bias may be worthwhile in exchange for a substantial reduction in
variance.
• Nevertheless, the bias should be small in large samples.
7 / 45

# Page 9
 appendix c Fundamentals of Mathematical Statistics 759
The unbiasedness of an estimator and the size of any possible bias depend on the 
 distribution of Y and on the function h. The distribution of Y is usually beyond our control 
(although we often choose a model for this distribution): it may be determined by nature 
or social forces. But the choice of the rule h is ours, and if we want an unbiased estimator, 
then we must choose h accordingly.
Some estimators can be shown to be unbiased quite generally. We now show that the 
sample average Y¯ is an unbiased estimator of the population mean m, regardless of the 
underlying population distribution. We use the properties of expected values (E.1 and E.2) 
that we covered in Section B.3:
 E(Y¯ )  E   (1/n)  ∑ 
i1
   
n
    Yi    (1/n)E    ∑ 
i1
   
n
    Yi    (1/n)    ∑ 
i1
   
n
    E (Yi )  
  (1/n)    ∑ 
i1
   
n
   m           (1/n)(nm )  m.
For hypothesis testing, we will need to estimate the variance 2 from a population 
with mean m. Letting { Y1, …,Yn} denote the random sample from the population with 
E(Y)  m  and Var(Y)  2, define the estimator as
 S2    1  n 1    ∑ 
i1
   
n
    (Yi  Y¯ )2, [c.5]
wu = E(W1) E(W2)
pdf of W1 pdf of W2
f(w)
Figure C.1  an unbiased estimator, W1, and an estimator with positive bias, W2.
© Cengage Learning, 2013
Copyright 2012 Cengage Learning. All Rights Reserved. May not be copied, scanned, or duplicated, in whole or in part. Due to electronic rights, some third party content may be suppressed from the eBook and/or eChapter(s). Editorial review has 
deemed that any suppressed content does not materially affect the overall learning experience. Cengage Learning reserves the right to remove additional content at any time if subsequent rights restrictions require it.
Source: Wooldridge (2013).
8 / 45

# Page 10
Unbiasedness of YandS 2
• Y1, . . . ,Yn are i.i.d. withE[Y i] =µand Var(Y i) =σ 2∀i.
• Then
E[Y] =E
[︄
1
n
n
∑
i=1
Yi
]︄
= 1
n
n
∑
i=1
E[Yi] i.d.= 1
n
n
∑
i=1
µ=µ
E[S2] =E
[︄
1
n−1
n
∑
i=1
(Yi− Y)2
]︄
=σ 2
9 / 45

# Page 11
Efficiency
• Efficiency:a general approach to compare unbiased
estimators.
Definition
If ˆθ1 and ˆθ2 are twounbiasedestimators ofθ, ˆθ1 isefficient
relative to ˆθ2 when
Var
(︁ ˆθ1
)︁
≤Var
(︁ ˆθ2
)︁
• Example. Which one of the two estimators YandY 1 ofµis
better?
• Comparing variance of biased estimators is meaningless.
Think about a trivial estimatorW=0ofµ.
10 / 45

# Page 12
 appendix c Fundamentals of Mathematical Statistics 761
An important implication of Var(Y¯)  2/n is that it can be made very close to zero by 
increasing the sample size n. This is a key feature of a reasonable estimator, and we return 
to it in Section C.3.
As suggested by Figure C.2, among unbiased estimators, we prefer the estimator 
with the smallest variance. This allows us to eliminate certain estimators from consider -
ation. For a random sample from a population with mean m  and variance 2, we know that  
Y¯ is unbiased, and Var(Y¯)  2/n. What about the estimator Y1, which is just the first ob -
servation drawn? Because Y1 is a random draw from the population, Var( Y1)  2. Thus,  
the difference between Var( Y1) and Var( Y¯ ) can be large even for small sample sizes. If  
n  10, then Var(Y1) is 10 times as large as Var( Y¯ )  2/10. This gives us a formal way  
of excluding Y1 as an estimator of m.
To emphasize this point, Table C.1 contains the outcome of a small simulation 
study. Using the statistical package Stata ®, 20 random samples of size 10 were gener -
ated from a normal distribution, with m   2 and 2  1; we are interested in estimating 
m  here. For each of the 20 random samples, we compute two estimates, y1 and  - y ; these 
values are listed in Table C.1. As can be seen from the table, the values for y1 are much 
more spread out than those for  - y :  y1 ranges from 0.64 to 4.27, while  - y  ranges only 
from 1.16 to 2.58. Further, in 16 out of 20 cases,  - y  is closer than y1 to m   2. The aver -
age of y1 across the simulations is about 1.89, while that for  - y  is 1.96. The fact that these 
averages are close to 2 illustrates the unbiasedness of both estimators (and we could get 
these averages closer to 2 by doing more than 20 replications). But comparing just the 
average outcomes across random draws masks the fact that the sample average Y¯  is far 
superior to Y1 as an estimator of m.
wu
f(w)
pdf of W1 
pdf of W2 
Figure C.2  the sampling distributions of two unbiased estimators of u.
© Cengage Learning, 2013
Copyright 2012 Cengage Learning. All Rights Reserved. May not be copied, scanned, or duplicated, in whole or in part. Due to electronic rights, some third party content may be suppressed from the eBook and/or eChapter(s). Editorial review has 
deemed that any suppressed content does not materially affect the overall learning experience. Cengage Learning reserves the right to remove additional content at any time if subsequent rights restrictions require it.
Source: Wooldridge (2013).
11 / 45

# Page 13
Sampling Variance of Y
• Y1, . . . ,Yn are i.i.d. withE[Y i] =µand Var(Y i) =σ 2.
• Then
Var(Y) =Var
(︄
1
n
n
∑
i=1
Yi
)︄
i.i.d.= σ2
n
• Important: The variance of Ydecreases asnincreases!
• This is a key feature of a reasonable estimator.
12 / 45

# Page 14
Mean Squared Error (MSE)
Definition
The MSE of an estimator ˆθofθis:
MSE( ˆθ):=E[( ˆθ−θ) 2]
=E[( ˆθ−E[ ˆθ] +E[ ˆθ]−θ) 2]
=Var( ˆθ) + (Bias[ ˆθ]) 2
• The MSE measures how far, on average, the estimator ˆθis
away fromθ.
• There is abias-variance trade-off.
• MSE allows us to compare two estimators when one or both
are biased.
HW: Show the last equality of the definition of the MSE.
13 / 45

# Page 15
Asymptotic (Large-Sample) Properties of
Estimators
14 / 45

# Page 16
Consistency
• Let ˆθ= ˆθn be an estimator ofθbased on a sample{X i}n
i=1:
Definition
ˆθn is aconsistent estimatorofθif for everyε>0,
P(| ˆθn−θ|>ε)→0asn→∞
• This means that the distribution of ˆθn becomes more and
more concentrated aboutθasnincreases.
• Consistency is the most basic requirement for a good
estimator.
• Intuitively, a good estimator ˆθshould be close toθwhennis large.
Notation. When ˆθn isconsistent, we say thatθis theprobability
limitof ˆθn, denoted plim( ˆθn) =θ. Alternatively, ˆθ
p
−→θ.
15 / 45

# Page 17
16 / 45

# Page 18
Law of Large Numbers (LLN)
Theorem (Law of Large Numbers)
LetY 1,Y 2, . . . ,Yn be i.i.d. random variables with meanµ. Then
plim(Yn) =µ
• Intuitively, to estimateµby Yn, we can get arbitrarily close to
µby choosing a sufficiently largen.
Example. Consider an experiment of tossing a fair coin 30000 times:
Xi =
{︄
1withp=0.5
0with1−p=0.5
Rn = 1
n
n
∑
i=1
Xi
p
−→E[X] =p
17 / 45

# Page 19
Unbiasedness vs. Consistency of Estimators
• Unbiasedness ?=⇒Consistency
Example.W n =Y 1
• Consistency ?=⇒Unbiasedness
Example.
Wn =
(︃
1+ 1
n
)︃
Y
• AnunbiasedestimatorW n with
Var(Wn)→0asn→∞
isconsistent.
18 / 45

# Page 20
Useful Properties of plim
• Letθbe a parameter and define a new parameterγ=g(θ)
for somecontinuousfunctiong.
• Suppose plim( ˆθ) =θ. Then the estimator ˆγ=g( ˆθ)satisfies
plim
(︁
g( ˆθ)⏞⏟⏟⏞
= ˆγ
)︁
=g
(︁
plim( ˆθ)⏞ ⏟⏟ ⏞
=θ
)︁
=γ
That is, ˆγis a consistent estimator ofγ.
• In contrast, supposeE[ ˆθ] =θ, then for a nonlinear functiong,
E
[︁
g( ˆθ)⏞⏟⏟⏞
= ˆγ
]︁
̸=g
(︁
E[ ˆθ]⏞⏟⏟⏞
=θ
)︁
=γ
19 / 45

# Page 21
Example
• Consider thesample variance:
S2
n = 1
n−1
n
∑
i=1
(Yi− Y)2
• S2
n is a unbiased and consistent estimator ofσ 2, i.e.
E[S2
n] =σ 2 and plim(S 2
n) =σ 2
• IsS n a unbiased and consistent estimator ofσ?
plim(Sn) =plim
(︃√︂
S2n
)︃
=
√︂
plim(S2n) =
√
σ2 =σ
E[Sn] =E
[︂√︂
S2n
]︂
̸=
√︂
E[S2n] =
√
σ2 =σ
20 / 45

# Page 22
Central Limit Theorem (CLT)
One of the most important theorems in probability and statistics.
Central Limit Theorem
SupposeY 1, . . . ,Yn are i.i.d. withE[Y i] =µand Var(Y i) =σ 2.
Then asn→∞,
Yn−µ
σ/√n
d−→N(0, 1)⇐⇒ √
n(Yn−µ) d−→N(0,σ 2)
regardless of the distribution ofY.
• TheY i’s don’t have to be normal for the CLT to work.
• So ifnis large, then
P
(︃ Yn−µ
σ/√n ≤z
)︃
≈Φ(z)or Yn
a∼N(µ,σ 2/n)
• Multiplying by√nmakes sure the variance remains constant asn→∞.
21 / 45

# Page 23
Fundamental Ideas of Statistical Inference
• We observe only one single sample and calculate thepoint
estimate ˆθusing that sample at hand.
• The point estimate ˆθis our best guess of the parameterθ.
• Is this ˆθa good guess?
• How far is ˆθaway fromθ?
• Understanding thesampling variationoruncertaintyof ˆθis
essential to answer the above questions.
• This also describes theprecisionof ˆθ.
22 / 45

# Page 24
Sampling Distributions and Quantifying Uncertainty
• The histogram of ˆθ(1), . . . , ˆθ(1000) is called thesampling distributionof
the point estimator ˆθ. Why “sampl-ing ”?
• Theuncertaintyorsampling variationis captured by the (spread or
standard deviation of the)sampling distributionof ˆθ.
23 / 45

# Page 25
• Do not get confused between:
thesample distributionof individual observations
vs.
thesampling distributionof an estimator
• Terminology for measures of spread:
Notation Name
(1)σpopulation standard deviation
(2)S,ssample standard deviation
(3)σ/√nsampling standard deviation of X
(4)S/√n,s/√nstandard error of X, denotedse( X)
Note: Wooldridge (2025, p.900) defines the standard error as “an estimate of the
standard deviation in the sampling distribution,” as in (4), although many authors
prefer to refer to (3) as the “standard error” instead.
Source: Wooldridge (2023, Table 1): “What is the standard error? (And how should
we compute it?),” 237,Journal of Econometrics.
• Thestandard erroris a measure of uncertainty, sampling
variation, precision, or error of the point estimate ˆθ.
24 / 45

# Page 26
Uses of Sampling Distributions
• Thesampling distributionandstandard errorof the point
estimator ˆθallow us to:
1. provide a plausible range of values of the parameterθ
=⇒confidence intervals.
2. make statement about whether the data provides
evidence to reject a hypothesis=⇒hypothesis testing.
25 / 45

# Page 27
Summary
• Allstatistics(point estimatorsof the populationparameters) have a
sampling distribution.
• The sampling distribution describes the variability of the point estimates
around the true population parameter value from sample to sample.
• The standard deviation of the sampling distribution (standard error) is a
measure of uncertainty (or precision). It is of prime importance for
statistical inference.
• We have only one sample and hence do not observe the sampling
distribution and cannot calculate the standard error.
• But, using the only one sample at hand, we can:
• obtain the sampling distribution via the (1) exact, (2) asymptotic⏞ ⏟⏟ ⏞
mathematical
,
or (3) bootstrap⏞ ⏟⏟ ⏞
computer simulation
approaches, and estimate the standard error.
• Thesampling distribution&standard errorare foundations of
confidence intervals and hypothesis testing.
26 / 45

# Page 28
Interval Estimation & Confidence Intervals
27 / 45

# Page 29
Interval Estimation and Confidence Intervals
• Suppose{Y 1, . . . ,Yn} i.i.d.∼N(µ,σ 2)withknownσ.
• Then the sampling distribution of Yis:
Y∼N(µ,σ 2/n)
• Standardizing Ygives:
P
(︄
q(α/2)< Y−µ
σ/√n <q(1−α/2)
)︄
=1−α
=⇒P
(︃
Y−q(1−α/2) σ√n <µ< Y−q(α/2) σ√n
)︃
=1−α
whereq(α)is theαth quantile ofN(0, 1).
28 / 45

# Page 30
• Letα=0.05for example. Theinterval estimatorofµwith
the coverage probability of 95% is
[︂
Y−1.96σ/
√
n, Y+1.96σ/
√
n
]︂
or
[︂
Y±1.96σ/
√
n
]︂
which is arandominterval.
• Theinterval estimateofµ(a.k.a. a 95%confidence
interval (CI)forµ) is
[︁
y±1.96σ/√n
]︁
.
• The probabilistic interpretation of a 95% CI:
29 / 45

# Page 31
Confidence Intervals WhenσIs Unknown
• In practice,σisunknownand can be estimated by
s=
√︄
1
n−1
n
∑
i=1
(yi− y)2
• But the interval[ y±1.96·s/ √n]is no longer the 95% CI!
• In fact, under normality:
Y−µ
σ/√n∼N(0, 1) =⇒ Y−µ
S/√n∼t n−1
=⇒The exact95%CI=
[︂
y±c ⏞⏟⏟⏞
0.975-quantile
oft n−1
·se( y)
]︂
for eachn
30 / 45

# Page 32
Asymptotic CIs for Nonnormal Populations
• In some applications, the population is clearlynonnormal:
Then Y−µ
σ/√n̸∼N(0, 1)and Y−µ
S/√n̸∼t n−1
• However, by the CLT,
Y−µ
S/√n
a∼N(0, 1)
The asymptotic95%CI=
[︂
y±1.96·se( y)
]︂
for sufficiently largen
cf. The exact95%CI=
[︂
y±2.23 ⏞⏟⏟⏞
0.975-quantile
oft n−1 forn=11
·se( y)
]︂
for eachnunder normality
31 / 45

# Page 33
Hypothesis Testing, Statistical Significance,
andp-Values
32 / 45

# Page 34
Hypothesis Testing
• SupposeX∼N(µ,σ 2)with unknownµand knownσ 2.
• We set two hypotheses:
H0 :µ=µ 0 (the null hypothesis)
H1 :µ̸=µ 0 (the alternative hypothesis)
• Given an i.i.d. sample(X 1, . . . ,X n), thetest statistic
X∼N(µ,σ 2/n).
• IfH 0 is true, thenull (sampling) distributionof Xis:
X∼N(µ 0,σ 2/n)
• Calculate x= (x 1 +···+x n)/n.
33 / 45

# Page 35
The Null Sampling Distribution of X
Given the null distribution of Xbelow, consider two possible
locations of theobserved x(data):
• PointAis more compatible withH 0.
• PointB:P( X>µ 0 +3σ) =0.0027, you could come to
either of the two conclusions:
(1)H 0 is correct, even though such large xis very unlikely.
(2)H 0 is false
34 / 45

# Page 36
Type I and Type II Errors
• How do you decide when to choose (1) versus (2)?
• There is no error-free testing procedure. The best you can do
is to establish somedecision rule, but there is no guaranteed
way of avoiding mistakes.
H0 is trueH 1 is true
RejectH 0
Type I Error
α
Correct Decision
power=1−β
Do not rejectH 0
Correct Decision
1−α
Type II Error
β
Note:
α=P(Type I Error) =P(rejectH 0|H 0 is true)
β=P(Type II Error) =P(do not rejectH 0|H 1 is true)
35 / 45

# Page 37
Significance Level
• The usual procedure is to rejectH 0 if the probability of getting such an
extreme estimate is less than some (small) probabilityp=0.05or0.01.
• So there is a 5% (1%) chance of the occurrence of Type I error.
• Thesignificance level (or the size) of a testis used to describe the risk
of a Type I error ifH 0 is true.
36 / 45

# Page 38
Statistical Significance
• When a test rejectsH 0 :µ=µ 0 at the 5% significance level,
it is common to say:
“the statistic isstatistically significant”
• When a test does not rejectH 0 :µ=µ 0 at the 5%
significance level, it is common to say:
“the statistic isnot statistically significant” orstatistically
insignificant.
37 / 45

# Page 39
Cont’d
• The decision “rejectH 0” is strong evidence againstH 0.
• The decision “do not rejectH 0” is not a strong statement:
• It does not mean the evidence supportsH 0.
• It only means there is insufficient evidence to rejectH 0.
• Failure to rejectH 0 is by itself not evidence.
38 / 45

# Page 40
tTests
• SupposeY∼N(µ,σ 2)with bothµandσ 2 unknown.
• The test statistic of testingH 0 :µ=µ 0 is
T= Y−µ 0
S/√n ∼t n−1 underH 0
• The sample observed value ofTis
t= y−µ 0
s/√n = y−µ 0
se(y)
wheres=
√︂
1
n−1 ∑n
i=1(yi− y)2.
• If we testH 0 :µ=0, then
t= y
s/√n = y
se(y)
39 / 45

# Page 41
Standard Normal andtDistributions
40 / 45

# Page 42
p-value
Definition
Thep-value is the probability of obtaining test results as least
asextremeas the result actually observed underH 0.
H0 H1 p-value
One-sided testµ≤µ 0 µ>µ 0 P(T≥t|H 0 is true)
One-sided testµ≥µ 0 µ<µ 0 P(T≤t|H 0 is true)
Two-sided testµ=µ 0 µ̸=µ 0 P(|T|≥|t||H 0 is true)
• Sometimes it seems unsatisfactory to use theT-based testto
simply report “RejectH 0” or “Do not rejectH 0”.
• Instead, the magnitude ofTsuggests a “degree of evidence”
againstH 0 =⇒thep-value based test.
41 / 45

# Page 43
• Take the right-tailed test. Thep-value based decision rule is:
RejectH 0 whent>q T(α)⇐⇒RejectH 0 whenp-value<α
• Interpretp-value as themarginal (or smallest) significance
level:
• It tells you how smallαwould need to be to rejectH 0.
• Thep-value is a measure of the strength of information
(evidence) againstH 0.
• For example,p-value=0.11means:
TrejectsH 0 for all significance levelα>0.11, but fail to
rejectH 0 for significance levelα<0.11.
42 / 45

# Page 44
Using Confidence Intervals for Testing Hypotheses
• Suppose[L,U] = (1−α)×100%confidence interval is
constructed.
• We rejectH 0 :µ=µ 0 againstH 1 :µ̸=µ 0 at theα×100%
level if:
µ0̸∈[L,U]
• There is a continuum of null hypothesesH 0 :µ=µ 0 that are
not rejected at theα×100%level for anyµ 0∈[L,U].
• Example. Suppose a95%CI is[−2.28,−0.02]. Then at the
5% level:
• H0 :µ=0is rejected againstH 1 :µ̸=0.
• H0 :µ=−2is not rejected againstH 1 :µ̸=−2.
43 / 45

# Page 45
Practical vs. Statistical Significance
• Thepoint estimates,confidence intervals, andstatistical
significanceare three kinds of evidence concerningθ.
• Practical(oreconomic)significanceis about thesignand
magnitudesof ˆθ.
• ˆθcan be statistically but not practically significant, without
being especially large in a practical sense.
• In any applications, it is important to discuss practical and
statistical significance.
44 / 45

# Page 46
Example. The effect of Freeway Widening
• AssumeY∼N(µ,σ 2)denotes the change in commute time after the
freeway was widened.
• TestingH 0 :µ=0vs.H 1 :µ<0to determine the effectiveness of the
freeway widening.
• Given a random sample ofn=900commuters, y=−3.6ands=32.7
(in minutes).
• Thetstatistic ist= −3.6
32.7/
√
900≈−3.30withp-value≈0.0005.
• We can conclude the freeway widening had a significantly significant
effect on average commute time.
• But the point estimate y=−3.6(minutes) seems pretty small.
45 / 45

