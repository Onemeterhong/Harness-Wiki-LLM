# Page 1
Introductory Econometrics I
Unit 2: Review of Fundamentals of Probability
Instructor: Jen-Che Liao
Department of Economics, National Chengchi University
September 17, 2026
0 / 71

# Page 2
Outline
Wooldridge Math Refresher B
• Random Variables and Distributions
• pmf, pdf, cdf, and quantiles
• Joint, Marginal and Conditional Distributions
• Full and Mean Independence and Uncorrelatedness
• Summarizing Distributions by their Features
• Mean, Variance, and Moments
• Covariance, Correlation, and Linear Dependence
• Conditional Expectations (the CEF) and conditional moments
• Normal and Related Distributions (for statistical inference)
1 / 71

# Page 3
The Probability Approach to Econometrics
• Quantitative analysisin modern economics and finance:
• Mathematical modelling of economic theory
• Empirical study of economic data (tovalidateeconomic
theory)
• The unification of
statistics (probability) + economic theory + mathematics
is powerful for understanding quantitative relations in modern
economics.
• Probabilityis a natural mathematical tool to study
uncertaintyin economics:
• Economic outcomes are inherently uncertain.
• Lots of uncertainty in real economic and financial markets.
• Economic agents usually make decisions under uncertainty.
2 / 71

# Page 4
Cont’d
• In modern econometrics,
(1) Any economy can be viewed asstochastic(orrandom) system
governed by someprobability law.
(2) Observed economic data can be viewed as arealizationof this
stochasticdata generating process (DGP).
• Using economic data,probability theoryandmathematical
statisticsallow us to learn the DGP⇒estimation + inference
Source: Wasserman (2005, Figure 1).
3 / 71

# Page 5
Experiments, Outcomes, and Sample Space
• Arandom experimentis arepeatableprocedure, with
well-defined possibleoutcomes, that terminates with an
outcome that cannot be predicted withcertainty.
• Sample spaceΩ:a set of all possibleoutcomesin a given
experiment:
• Flip a coin once:Ω={H,T}
• Flip a coin twice:Ω={HH,HT,TH,TT}
• Typical element inΩis denotedω.
• A realization of uncertainty will lead to the selection of a
particularω∈Ω.
4 / 71

# Page 6
Type Experiment Sample spaceΩ
Finite Roll a six-sided dieΩ={1, 2, 3, 4, 5, 6}
Bernoulli experimentsΩ={0, 1}
Countably Toss a coin until firstΩ={H,TH,TTH,TTTH, . . .}
infinite head appears
Count number of customersΩ={0, 1, 2, . . .}
in a time interval
Uncountable Measure the waiting timeΩ= [0,∞)
for a bus
Measure the price changeΩ=R
5 / 71

# Page 7
Events
• Subsets ofΩare often calledeventsand are generally
denoted by capital Roman letters such asA,B, orC.
• Example. If we toss a coin twice, the event that the first toss
is head isA={HH,HT}.
• An eventAoccurs whenever the individualω∈Ωis selected
in the random experiment happens to lie inA.
6 / 71

# Page 8
Probabilities
• For a given eventA, the symbolP(A)represents “the
probability that eventAoccurs.”
• Other common notations includeP(A)and Pr(A).
• Can we assign probabilities to eachω∈Ω?
• Yes whenΩiscountable.
E.g., Flip a coin twice:Ω={HH,HT,TH,TT}and defineA
to be the event that exactly one head occurs:
P(A) = ∑
ω∈A
P({ω}) =P({HT}) +P({TH}) =1/2
• WhenΩisuncountable, assign probabilities toevents
(subsets ofΩ), not to eachω∈Ω.
E.g.,Ω= [0, 1]and eventA={ω:ω≤1/2}= [0, 1/2):
1/2=P(A)̸= ∑
ω∈A
P({ω}) =0
7 / 71

# Page 9
Random Variables (rv)
Definition
Consider a random experiment with a sample spaceΩ. A func-
tionX:Ω→R, which assigns to each elementω∈Ωone
and only onereal numberX(ω) =x∈R, is called arandom
variable.
• TherangeofXis the set of real numbers:
D:={x:x=X(ω)for eachω∈Ω}
• Dis a countable set=⇒Xis called adiscreterv.
• Dis an interval=⇒Xis called acontinuousrv.
8 / 71

# Page 10
Examples
• Consider an experiment of tossing a coin twice:
Ω={HH,HT,TH,TT}
• LetXdenote the number of heads in the two trials.
• ThenX(·)is thought of as a set function that maps the
sample spaceΩto real numbers{0, 1, 2}.
• Define eventAas the event that exactly one head occurs:
A:={X=1}={ω:X(ω) =1}={HT,TH}
=⇒P(A) =P(X=1) =P(ω:X(ω) =1) =P({HT}or{TH})
= 1
4 + 1
4 = 1
2
9 / 71

# Page 11
9 / 71

# Page 12
Notation
• It is standard to denote a random variable with uppercase
letters, e.g.,
X,Y,Z, Y
and itsrealizedvalues with the corresponding lowercase
letters, e.g.
x,y,z, y
• X=x: the random variableXtakes on some specific valuex.
10 / 71

# Page 13
Discrete Random Variables and pmf
• The rangeDofXis a countable set, e.g.D={x 1, . . . ,x k}.
• Xtakes only afinite(orcountably infinite) number of values.
• E.g., Bernoulli:P(X=1) =pandP(X=0) =1−p
• Possion:P(X=k) = e−1
k! ,k=0, 1, 2, . . .
• Theprobability mass function (pmf)ofXis
P(X=x j)⏞ ⏟⏟ ⏞
pmf
=P({ω:X(ω) =x j}) =p j,j=1, 2, . . . ,k
0<p j <1∀jand
k
∑
j=1
pj =1
which is read as: “The probability thatXtakes on the value
xj is equal top j.”
11 / 71

# Page 14
Example
• SupposeXis the number of free throws made out of two
attempts and its pmf is
P(X=0) =0.2,P(X=1) =0.44,P(X=2) =0.36
Source: Wooldridge (2019). 12 / 71

# Page 15
Continuous Random Variables and pdf
• The rangeDofXisuncountable, e.g.,
D= (l,u),−∞≤l<u≤∞
• Xcan takeanyvalue inRwithin a bounded or unbounded
interval, e.g., prices, wages...
• P(X=x) =0for anyx∈(l,u).
• Theprobability density function (pdf)ofX:
P(a<X<b) =P({ω∈Ω:a<X(ω)<b}) =
∫︂ b
a
fX(x)⏞⏟⏟⏞
pdf
dx
• A common shorthand is to write:
X∼f X :Xhas a density functionf X
13 / 71

# Page 16
• P(a≤X≤b)is theareaunder the pdf ofXbetween points
aandb.
Source: Wooldridge (2019).
14 / 71

# Page 17
Cumulative Distribution Functions (cdf)
Definition
ThecdfofXis defined for any real numberxby
F(x):=P(X≤x)
• Also called thedistribution function.
• A common shorthand isX∼F.
• Xhas a distribution functionF.
• Xis distributed asF.
15 / 71

# Page 18
• Xis a discrete rv if its cdfF(x)is astepfunction ofx.
• Xis a continuous rv if its cdfF(x)iscontinuous.
16 / 71

# Page 19
Important Properties of cdf
IfF(x)is a cdf, then
• F(x)is nondecreasing: Ifa<b, thenF(a)≤F(b).
• lim
x→−∞
F(x) =0andlim
x→∞
F(x) =1.
• F(x)is right-continuous:lim
x↓x 0
F(x) =F(x 0).
Example. In the free-throw example, find and drawF(x).
17 / 71

# Page 20
Cont’d
• For any numberc,
P(X>c) =1−F(c)
• For any numbersa<b,
P(a<X≤b) =F(b)−F(a)
• For continuousX,
P(X≥c) =P(X>c)
P(a≤X≤b) =P(a<X≤b) =P(a≤X<b) =P(a<X<b)
18 / 71

# Page 21
Quantiles
Definition
Theτthquantileof a random variable is defined as:
q(τ):=inf{x∈R:F(x)≥τ}, 0<τ<1
• IfFis strictly increasing, then:
q(τ):=the uniquexsuch thatF(x) =τ
In this case,
τ=F(q(τ)) =⇒q(τ) =F −1(τ)
19 / 71

# Page 22
Visualizing the Relationship BetweenF(x)andq(τ)
20 / 71

# Page 23
Graphical Representations ofτth quantile
F(q(τ)):=P(X≤q(τ)) =
∫︂ q(τ)
∞
f(x)dx=τ
21 / 71

# Page 24
A More Complicated Case
Example.Fis flat in[x 2,x 3)and has two jumps atx 1 andx 3.
Flat spots inF(x)corresponds to jumps inq(τ)and vice versa.
x1 x2 x3 x4
1
τ3
τ′
τ2
τ1
F(x)
τ1
τ2 τ3 1x1
x2
x3
x4
q(τ)
22 / 71

# Page 25
• q(τ)is also the100×τthpercentileof the distribution.
• Special quantiles:
• Themedianis the 0.5th quantile of the distribution.
• Thequartilesare the 0.25, 0.5, and 0.75 quantiles.
• Thequintilesare the 0.2, 0.4, 0.6, and 0.8 quantiles.
• Thedecilesare the0.1, 0.2, . . . , 0.9quantiles.
• Quantiles are useful summaries of thespreadof the
distribution.
• q(τ)is used to determinecritical valuesfor hypothesis
testing.
23 / 71

# Page 26
Finding Critical Values Through Quantiles
• Example. LetX∼Fwith symmetry & strict increasing.
• Find the valuec>0such that:
P(−c≤X≤c) =1−α=⇒c=q(1−α/2)
• WhenF=Φ,z α/2 :=q(1−α/2) =Φ −1(1−α/2).
24 / 71

# Page 27
Multivariate Distributions
25 / 71

# Page 28
Joint, Marginal and Conditional Distributions
• LetXandYbe RVs with thejoint pdff XY(x,y).
• Themarginal pdfofXis
fX(x) =
⎧
⎪⎨
⎪⎩
∑
y
P(X=x,Y=y)for discreteXandY
∫︂ ∞
−∞
fXY(x,y)dyfor continuousXandY
• The marginal pdff Y(y)is defined analogously.
• The marginalf X(x)andf Y(y)alone do not completely
describe the jointf XY(x,y).
26 / 71

# Page 29
Example: Same Marginals, Different Joint pdf
• Consider two joint pdfsf(x,y)andg(x,y)ofXandY:
f(x,y)Y=0Y=1g(x,y)Y=0Y=1
X=01/12 3/12X=01/6 1/6
X=15/12 3/12X=11/3 1/3
• The marginal pdfs associated withf(x,y)are
fX(0) = ∑
y∈{0,1}
f(0,y) = 4
12 ,f X(1) = ∑
y∈{0,1}
f(1,y) = 8
12
fY(0) = ∑
x∈{0,1}
f(x, 0) = 6
12 ,f Y(1) = ∑
x∈{0,1}
f(x, 1) = 6
12
• Check the marginal pdfsg X(x)andg Y(y)associated withg(x,y).
27 / 71

# Page 30
Independence
Definition
Two random variablesXandYare said to beindependent
(denotedX⊥ ⊥Y) if and only if
fXY(x,y) =f X(x)·f Y(y)∀x,y∈R
• Also called statistical independence or full independence.
• IfXandYare not independent, then they are said to be
dependent.
28 / 71

# Page 31
Conditional Distributions
• In econometrics, we are usually interested in howYis related
to one or more other variablesX.
• The information about howXaffectsYis contained in the
conditional distribution ofYgivenX:
fY|X (y|x) = fXY(x,y)
fX(x) =⏞⏟⏟⏞
ifX⊥ ⊥Y
fX(x)f Y(y)
fX(x) =f Y(y)
for all values ofxandf X(x)>0.
29 / 71

# Page 32
Visualizingf XY(x,y),f X(x), andf Y|X (y,x)
Source: Pitman (2006, Sec. 6.3: Figure 1).
30 / 71

# Page 33
Visualizing Distributions and Data Points
31 / 71

# Page 34
Regression Analysis
• Regression analysisis concerned with how the conditional
distributionf Y|X (y|x)of a responseYvaries withX=x.
Source: Revised from Fox (2016, Figure 2.4).
• The important summary features off Y|X (y|x)are:
• Conditional expectations (means):E[Y|X=x].
• Conditional variances: Var(Y|X=x).
• Conditional skewness and conditional kurtosis
• Conditional quantiles:q Y|X (τ|X=x).
32 / 71

# Page 35
Source: Angrist and Pischke (2009).
33 / 71

# Page 36
Econometric Models
• The class ofconditional momentsand the class of
conditional quantilesare summary characterizations of the
conditional distributionf Y|X (y|X=x).
• Aneconometric modelis a mathematical model (i.e., an
assumed functional form with a finite number of unknown
parameters) for theconditional momentorconditional
quantiles.
• Econometrics analysis typically centers on the first two
conditional moments.
• Modelling conditional quantiles is widely used.
34 / 71

# Page 37
• WritingE[Y|X=x] =a+bxis aBIG assumption.
• E[Y|X=x]could benonlinear. In that case, we hope:
E[Y|X=x]≈a+bx
Source: Fox (2016, Figure 2.3).
35 / 71

# Page 38
Summarizing Distributions
by Their Features
36 / 71

# Page 39
• The distributions tell us everything about the behavior of
random variables and their relationships.
• Summary features off X(x):
• Center: Mean (expectation, expected values), Median
• Spread: Variance, Standard Deviation, Quantiles
• Shape: Skewness and Kurtosis (thickness of the tail of the
distribution)
• Thejoint distributionf XY(x,y): Covariance and correlation
coefficients describe the relationships between random
variables.
• Theconditional distributionf Y|X=x (y,x):
• E[Y|X]and Var(Y|X)are of primary interest in
econometric analysis.
• Conditional versions of quantiles, skewness, and kurtosis
37 / 71

# Page 40
Expectation
• Theexpectationis also called theexpected value,average,
orpopulation meanof the distribution.
• We prefer the labels “expectation” or “expected value.”
• For discreteX,
E[X]:= ∑
x
x fX(x)andE[g(X)]:= ∑
x
g(x)f X(x)
• For continuousX,
E[X]:=
∫︂ ∞
−∞
x fX(x)dxandE[g(X)]:=
∫︂ ∞
−∞
g(x)f X(x)dx
38 / 71

# Page 41
Properties of Expected Values
For constantsa,b, andc,
1.E[aX+b] =aE[X] +b
2.Linearity of expectations:
E[aX+bY+c] =aE[X] +bE[Y] +c
3.
X⊥ ⊥Y=⇒E[XY] =E[X]E[Y]
4. For some functiong(·),
E[g(X)] ?=g(E[X])
39 / 71

# Page 42
Jensen’s Inequality
Definition
SupposeE[X]<∞andE[g(X)]<∞. Then:
g(E[X])≤E[g(X)]for aconvexfunctiong(x)
E[g(X)]≤g(E[X])for aconcavefunctiong(x)
Example.
exp(E[X])≤E[exp(X)]
E[X] 2≤E[X 2]
E[log(X)]≤log(E[X])
E[X 1/2]≤(E[X]) 1/2
40 / 71

# Page 43
41 / 71

# Page 44
Variance
• The(population) varianceof the random variableXis
defined as:
σ2
X =Var(X):=E[(X−µ X)2]withµ X≡E[X]
• The(population) standard deviationofXis
sd(X) =
√︂
Var(X) =
√︂
σ2
X =σ X
42 / 71

# Page 45
Properties of Variance
LetXandYbe RVs anda,b, andcare constants:
1. Var(X) =E[X 2]−E[X] 2
2. Var(X) =0⇐⇒ ∃cs.t.P(X=c) =1
• Xis said to be adegenerateRV.
3. Var(aX+b) =a 2Var(X)
4. sd(aX+b) =|a|sd(X)
5. Var(aX+bY) =a 2Var(X) +b 2Var(Y) +2abCov(X,Y)
43 / 71

# Page 46
Standardization
• A random variableXhasE[X]≡µand sd(X)≡σ.
• StandardizingXmeans
Z≡ X−µ
σ =⇒E[Z] =0and Var(Z) =1
• Zis called a standardized random variable or z-transform ofX
in introductory statistics.
44 / 71

# Page 47
Moments
Definition
• LetXbe a random variable. For each integerm, themth
momentofX(orF X(x)) is
µ′
m :=E[X m] =
∫︂
xm dF(x) =
∫︂
xm f(x)dx
• Themthcentral momentofXisµ m :=E[(X−µ) m],
whereµ≡µ ′
1 :=E[X].
• IfE[|X| m] =∞, then themth moment is said not to exist.
• IfE[|X| m]<∞, then so does thejth for allj≤m.
• E[X 2]<∞is said to be the finite second moment.
• For a symmetric distribution,µ m =0for oddmifµ m exists.
45 / 71

# Page 48
Cauchy Distributions
• LetXhave a Cauch(0, 1)distribution:
f(x) = 1
π
1
1+x 2 for−∞<x<∞
E|X|=
∫︂ ∞
−∞
|x|f(x)dx= 2
π
∫︂ ∞
0
x
1+x 2 dx=∞
46 / 71

# Page 49
Skewness
• The population coefficient of skewness ofXis defined as its
standardized3rd central moment:
E[Z3] =E
[︄(︃ X−µ X
σX
)︃3]︄⎧
⎪⎨
⎪⎩
>0=⇒Xis skewed to the right
=0=⇒Xis symmetric
<0=⇒Xis skewed to the left
47 / 71

# Page 50
Symmetric Distributions
Definition
• The distribution ofXissymmetricabout the meanµif
and only if:
X−µ∼−(X−µ)
• For any constanta,
P(X−µ≤a) =P(−(X−µ)≤a)
=⇒F(µ+a) =1−F(µ−a)for continuousF
• If densityf(x)exists, then:
f(µ+a) =f(µ−a)for any constanta
48 / 71

# Page 51
Kurtosis
• The peakedness of a distribution is calledkurtosis.
• The population coefficient ofkurtosisis defined as its
standardized4th central moment::
E[Z4] =E
[︄(︃ X−µ X
σX
)︃4]︄⎧
⎪⎨
⎪⎩
>3=⇒positive kurtosis (leptokurtic)
=3=⇒mesokurtic distributions
<3=⇒negative kurtosis (platykurtic)
Source: DeCarlo (1997).
49 / 71

# Page 52
Covariance and Correlation
• There are three common measures oflinear correlation
between random variablesXandY.
1.CovarianceofXandYis defined as:
σXY≡Cov(X,Y):=E[(X−µ X)(Y−µ Y)]
2. Thecorrelation correlationofXandYis astandardized
version of Cov(X,Y):
ϱXY≡Corr(X,Y):= Cov(X,Y)
sd(X)sd(Y) ≡ σXY
σXσY
3.Slope of the regression line
50 / 71

# Page 53
Properties of Covariance and Correlation
1. Cov(X,X) =Var(X)
2. Cov(X,Y) =Cov(Y,X)
3. Cov(X,Y) =E[XY]−E[X]E[Y]
4. For any constantsa,b,c, andd,
Cov(aX+b,cY+d) =acCov(X,Y)
51 / 71

# Page 54
5. Different from Cov(X,Y),
−1≤Corr(X,Y)≤1
Corr(X,Y)
⎧
⎪⎪⎪⎪⎪⎪⎨
⎪⎪⎪⎪⎪⎪⎩
=1perfectly positively correlated
>0positively correlated
=0uncorrelated
<0negatively correlated
=−1perfectly negatively correlated
6. For constantsa,b,c, andd,
Corr(aX+b,cY+d) =
{︄
Corr(X,Y)ifac>0
−Corr(X,Y)ifac<0
• RescalingX,Yor both does not change the magnitude of
Corr(X,Y).
52 / 71

# Page 55
Linear Dependence
• XandYare linearly dependent if
Y=a+bXfor constantsaandb̸=0
• Corr(X,Y) =1⇐⇒Y=a+bXforb>0
• Corr(X,Y) =−1⇐⇒Y=a+bXforb<0
53 / 71

# Page 56
Important Implications ofX⊥ ⊥Y
X⊥ ⊥Y=⇒Cov(X,Y) =0⏞ ⏟⏟ ⏞
zero covariance
or uncorrelatedness
Equivalently,
• Corr(X,Y) =0
• E[XY] =E[X]E[Y]
• Var(X±Y) =Var(X) +Var(Y)
• More generally,
Var
(︄
n
∑
i=1
Xi
)︄
=
n
∑
i=1
Var(Xi)
54 / 71

# Page 57
Not All Interesting Correlations Are Linear
• Cov(X,Y) =0̸=⇒X⊥ ⊥Y.Zero correlationcan mean
many things!
Source: de Mesquita and Fowler (2021, Figure 2.5).
• It is important, more than just computing correlations, to look
at the data.
55 / 71

# Page 58
Conditional Expectations
• Theconditional expectationofYgivenX=xis
E[Y|X=x] = ∑
y
y fY|X (y|x)(discreteY)
E[Y|X=x] =
∫︂
y fY|X (y|x)dy(continuousY)
• E[Y|X]is a function ofXand hence a random variable.
• E[Y|X=x]allows us to describe how the “center” of
fY|X (y|x)changes asX=xchanges.
56 / 71

# Page 59
Useful Properties of Conditional Expectation
• CE.1: For any functionc(X),
E[c(X)|X] =c(X)
• CE.2 (Linearity of Conditional Expectations): For functions
a(X)andb(X),
E[a(X)Y+b(X)|X] =a(X)E[Y|X] +b(X)
• CE.3: IfX⊥ ⊥Y, thenE[Y|X] =E[Y]. (mean independence)
X⊥ ⊥Y=⇒E[Y|X] =E[Y] =⇒Cov(X,Y) =0
57 / 71

# Page 60
• CE.4: Law of Iterated Expectations (LIE):
E[E[Y|X]] =E[Y]
• More generally, CE.4’:
E[Y|X] =E[E[Y|X,Z]|X] =E[E[Y|X]|X,Z]
• CE.5:
E[Y|X] =E[Y] =⇒Cov(a(X),Y) =0
for any functiona(X).
58 / 71

# Page 61
Conditional Variance
• Var(Y|X=x)is simply the variance off Y|X (y|x):
Var(Y|X=x):=E[(Y−E[Y|X=x]) 2|X=x]
=E[Y 2|X=x]−(E[Y|X=x]) 2
• Example. Var(saving|income) =400+0.25×income.
• CV.1: IfX⊥ ⊥Y, then Var(Y|X) =Var(Y).
Intuition: The conditional distribution ofYgivenXdoes not depend on
Xand Var(Y|X)is a feature of this distribution.
• Does the LIE apply to conditional variances?
E[(Var(Y|X)] ?=Var(Y)
59 / 71

# Page 62
The Normal and Related Distributions
60 / 71

# Page 63
(Standard) Normal Distributions
• Thenormalrandom variableX∼N(µ,σ 2)with the pdf
f(x) = 1
σ
√
2π
exp
(︃−(x−µ) 2
2σ2
)︃
,−∞<x<∞
• Thestandard normalrandom variableZ:= X−µ
σ ∼N(0, 1):
pdf:ϕ(z) = 1√
2π
exp
(︃−z2
2
)︃
,−∞<z<∞
cdf:Φ(z) =P(Z≤z) =
∫︂ z
−∞
ϕ(z)dz
61 / 71

# Page 64
• Important formulas: For constantsa,b,c,
• P(Z<−c) =P(Z>c) =1−Φ(c)
• P(a≤Z≤b) =Φ(b)−Φ(a)
• P(|Z|>c) =P(Z>c) +P(Z<−c) =2P(Z>c) =
2(1−Φ(c))
62 / 71

# Page 65
Additional Properties ofN(µ,σ 2)
• IfX∼N(µ,σ 2), then
aX+b∼N(aµ+b,a 2σ2)
• IfXandYare jointly normally distributed, then
X⊥ ⊥Y⇐⇒Cov(X,Y) =0
• Any linear combination of independent normal random
variables has a normal distribution.
• Example. DefineW=X 1 +2X 2−3X 3 withX i
i.i.d.
∼N(µ,σ 2).
ThenW∼N(0, 14σ 2).
63 / 71

# Page 66
Lognormal Distribution:X∼Lognormal(µ,σ 2)
• LetY=log(X)∼N(µ,σ). ThenX∼Lognormal(µ,σ 2).
• Xis called a lognormal random variable.
• Note:µandσ 2 are not the mean and variance ofX.
• It is the distribution ofX=exp(Y): the exponential (instead
of the logarithm) of a normal variableY.
• The lognormal distribution is very popular in modelling
variables that are nonnegative and skewed to the right.
• Example. income, wages, asset prices, commodity prices.
64 / 71

# Page 67
X∼Lognormal(µ,σ 2)
Source: Hong (2017, Figure 4.8)
65 / 71

# Page 68
Chi-squared Distributions
• SupposeZ 1,Z 2, . . . ,Z n
i.i.d.
∼N(0, 1).
• Define a new random variableX:
X:=
n
∑
i=1
Z2
i ∼χ 2
n
E[X] =nand Var(X) =2n
• Xhas a Chi-squared distribution withndegrees of freedom.
• A special case:Z∼N(0, 1) =⇒Z 2∼χ 2
1.
66 / 71

# Page 69
• Theχ 2
n distribution is askewed to the rightandleptokurtic
distribution.
• When the dfn→∞,χ 2
n becomes an approximately normal
distribution with meannand variance2n.
Source: Wooldridge (2019).
67 / 71

# Page 70
StudenttDistributions
• LetX∼χ 2
n,Z∼N(0, 1)andX⊥ ⊥Z.
• Define a new random variableT:
T:= Z√
X/n
∼t n
• Thas a (Student)tdistribution withndegrees of freedom.
• The pdf ofTcan be obtained by the transformation
technique.
• Thetdistribution is the workhorse in classical statistics and
multiple regression analysis.
68 / 71

# Page 71
Source: Dougherty (2016).
69 / 71

# Page 72
FDistribution
• LetX 1∼χ 2
k1
,X 2∼χ 2
k2
andX 1⊥ ⊥X2.
• Define a new random variableF:
F:= X1/k1
X2/k2
∼F k1,k2
• The random variableFhas anFdistribution with(k 1,k 2)
degrees of freedom.
• The transformation technique can be used to obtain the pdf
ofF.
• TheFdistribution is another important distribution for
classical hypothesis testing in multiple regression analysis.
70 / 71

# Page 73
Source: Wooldridge (2019).
71 / 71

# Page 74
Relationships Among Normal,χ 2,t, andFDistributions
• Z∼N(0, 1) =⇒Z 2∼χ 2
1 =F 1,∞
• F∼F k1,k2 =⇒F −1 =
(︂
X1/k1
X2/k2
)︂−1
= X2/k2
X1/k1
∼F k2,k1
• T∼t k2 =⇒T 2 =
(︂
Z√
X/k 2
)︂2
= Z2
X/k 2
∼F 1,k2
• F∼F k1,k2 =⇒k 1F a∼χ 2
k1
ask 2→∞, ork 1F d−−−→
k2→∞
χ2
k1
:
F= X1/k1
X2/k2
and X2
k2
= 1
k2
k2
∑
i=1
Z2
i
p
−→E[Z 2
i ] =1ask 2→∞
=⇒k 1F≈X 1∼χ 2
k1 ,butk 1F̸∼χ 2
k1 for finitek 2
Alternatively,F∼F k1,∞ =⇒k 1F∼χ 2
k1
.
71 / 71

# Page 75
Theorem
LetX 1, . . . ,X n be iid random variables:X 1, . . . ,X n
iid
∼N(ν,σ 2).
Define the random variables:
X= 1
n
n
∑
i=1
Xi andS 2 = 1
n−1
n
∑
i=1
(Xi− X)2
Then
(a) X∼N(µ,σ 2/n).
(b) XandS 2 are independent.
(c) The random variable (n−1)S 2
σ2 ∼χ 2
n−1.
(d) The random variableT= X−µ
S/√n∼t n−1.
Remark. One implication of (c) is thatE[S 2] =σ 2, but theχ 2
n−1 distribution is
not required for this result to hold.
71 / 71

