---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit7
aliases:
  - OLS漸近理論
  - 一致性
  - 漸近常態性
  - 大樣本推論
up: "[[計量經濟學索引]]"
related: "[[Unit6_多元迴歸推論整理]]"
---

# Unit 7：OLS 漸近理論（Asymptotics）概念整理

> **來源**：Introductory Econometrics I — Unit 7: OLS Asymptotics in Multiple Regression Analysis
> Instructor: Jen-Che Liao｜National Chengchi University｜November 19, 2026
> 參考教材：Wooldridge Chapter 5

---

## 目錄

1. [漸近分析的動機（Motivation）](#1-漸近分析的動機motivation)
2. [OLS 的一致性（Consistency）](#2-ols-的一致性consistency)
3. [OLS 作為最佳線性近似（Best Linear Approximation）](#3-ols-作為最佳線性近似best-linear-approximation)
4. [遺漏變數偏誤的漸近版本（Asymptotic OVB）](#4-遺漏變數偏誤的漸近版本asymptotic-ovb)
5. [OLS 的漸近常態性（Asymptotic Normality）](#5-ols-的漸近常態性asymptotic-normality)
6. [漸近標準誤與大樣本推論（Asymptotic Inference）](#6-漸近標準誤與大樣本推論asymptotic-inference)
7. [實務意涵（Practical Implications）](#7-實務意涵practical-implications)
8. [總結核心架構圖](#8-總結核心架構圖)

---

## 1. 漸近分析的動機（Motivation）

### CLM 有限樣本性質回顧

在前面幾個單元中，我們已經建立了古典線性模型（Classical Linear Model, CLM）的完整有限樣本（Finite-Sample）推論體系。每一層假設的加入，都會為 OLS 估計量解鎖一組新的統計性質：

| 假設組合 | 解鎖的性質 | 定理依據 | 適用場景 |
|:---|:---|:---|:---|
| **MLR.1–MLR.4** | **不偏性（Unbiasedness）**：$E[\hat{\beta}_j] = \beta_j$ | Theorem 3.1 | 任何樣本大小 $n$ |
| **+ MLR.5** | **抽樣變異數公式**：$\text{Var}(\hat{\beta}_j \mid \mathbf{X}) = \frac{\sigma^2}{SST_j(1 - R_j^2)}$<br>**BLUE（Gauss-Markov）**：OLS 是最佳線性不偏估計量 | Theorem 3.2 & 3.4 | 任何樣本大小 $n$ |
| **+ MLR.6** | **精確抽樣分配**：$\hat{\beta}_j \mid \mathbf{X} \sim N(\beta_j, \text{Var}(\hat{\beta}_j \mid \mathbf{X}))$<br>$t$ 統計量 $\sim t_{n-k-1}$；$F$ 統計量 $\sim F_{q, n-k-1}$ | Theorem 4.1 & 4.2 | 任何樣本大小 $n$（精確分配） |

### 經濟資料的常見違反

然而，古典線性模型的完整框架（特別是 MLR.6 常態分配假設）在面對真實經濟資料時，經常遇到嚴峻的挑戰：

1. **非常態性（Nonnormality）**：所得、財富、公司規模等經濟變數通常呈現**右偏（Right-skewed）** 分配，誤差項 $u$ 極少服從完美的常態分配。
2. **異質變異數（Heteroskedasticity）**：隨著解釋變數（如所得水準）增大，誤差項的離散程度也跟著改變，$\text{Var}(u \mid \mathbf{X}) \neq \sigma^2$。
3. **序列相關（Serial Correlation）**：在時間序列資料中，今日的誤差與昨日的誤差往往高度相關，違反 i.i.d. 假設。

在 CLM 框架之外，有限樣本的精確分配通常**極難甚至無法推導**。

### 大樣本方法的優勢與工具

幸運的是，當樣本數 $n$ 夠大時，我們可以借助兩大機率論基石，繞過精確分配的推導困難：

| 工具 | 功能 | 在 OLS 理論中的角色 |
|:---|:---|:---|
| **弱大數法則（WLLN）** | 樣本平均 $\xrightarrow{p}$ 母體期望值 | 建立 OLS 的**一致性**（$\hat{\beta}_j \xrightarrow{p} \beta_j$） |
| **中央極限定理（CLT）** | 標準化樣本平均 $\xrightarrow{d}$ 常態分配 | 建立 OLS 的**漸近常態性**（$\sqrt{n}(\hat{\beta}_j - \beta_j) \xrightarrow{d} N(0, \cdot)$） |

**核心訊息**：大樣本方法讓我們在**更弱的假設**下（不需要 MLR.6），仍然能進行近似有效的統計推論。

- 一致性：僅需 MLR.1–4（甚至可放寬為 MLR.4'）
- 漸近常態性與推論：僅需 MLR.1–5

> **直觀說明**
> 有限樣本理論就像你用一把精密的手術刀，每一步都要求完美的條件（特別是常態假設）才能精確地描述 OLS 估計量的行為。但大樣本理論就像一台粗獷但強大的推土機：即便條件不完美（誤差非常態），只要樣本量夠大、一些基本假設成立，大數法則和中央極限定理就會自動幫你把統計推論拉回正軌。這就是為什麼計量經濟學如此重視大樣本方法——因為現實世界的資料幾乎永遠不會完美符合古典假設。

---

## 2. OLS 的一致性（Consistency）

### 2.1 Theorem 5.1 完整陳述

> **定理 5.1（OLS 估計量的一致性）**
> 在假設 **MLR.1 至 MLR.4** 成立下，OLS 估計量為母體真實參數的一致估計量（Consistent Estimator）：
> $$\text{plim}(\hat{\beta}_j) = \beta_j \quad \text{或} \quad \hat{\beta}_j \xrightarrow{p} \beta_j, \quad j = 0, 1, \dots, k$$

一致性的意義：當樣本數 $n \to \infty$ 時，OLS 估計量 $\hat{\beta}_j$ 會以任意高的機率無限接近母體真值 $\beta_j$。

### 2.2 SLR 完整推導

我們先從簡單線性迴歸（SLR）的案例出發，推導一致性的核心邏輯。

回顧 SLR 中 $\hat{\beta}_1$ 的代數表示式：

$$\hat{\beta}_1 = \frac{\sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y})}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

將 $Y_i = \beta_0 + \beta_1 X_i + u_i$ 代入分子，可得：

$$\hat{\beta}_1 = \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X}) u_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

注意到分子與分母分別可以寫成**樣本共變異數**與**樣本變異數**的形式：

$$\hat{\beta}_1 = \beta_1 + \frac{\widehat{\text{Cov}}(X, u)}{\widehat{\text{Var}}(X)}$$

其中：

$$\widehat{\text{Cov}}(X, u) = \frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X}) u_i, \qquad \widehat{\text{Var}}(X) = \frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2$$

取概率極限：

$$\text{plim}(\hat{\beta}_1) = \text{plim}\left(\beta_1 + \frac{\widehat{\text{Cov}}(X, u)}{\widehat{\text{Var}}(X)}\right) = \beta_1 + \frac{\text{Cov}(X, u)}{\text{Var}(X)}$$

其中最後一步使用了 WLLN（見 2.4 節）使得 $\widehat{\text{Cov}}(X,u) \xrightarrow{p} \text{Cov}(X,u)$ 且 $\widehat{\text{Var}}(X) \xrightarrow{p} \text{Var}(X)$，以及連續映射定理（Continuous Mapping Theorem）處理比值的收斂。

由 SLR.4（$E[u \mid X] = 0$）可推出 $\text{Cov}(X, u) = 0$，故：

$$\text{plim}(\hat{\beta}_1) = \beta_1 + \frac{0}{\text{Var}(X)} = \beta_1$$

> **直觀說明**
> 一致性告訴我們：OLS 估計量之所以在大樣本下能逼近真值，是因為「樣本共變異數」和「樣本變異數」在大樣本下都會收斂到它們的母體對應量。而 $\text{Cov}(X, u) = 0$ 這個外生性條件確保了誤差項中沒有任何與 $X$ 有關的資訊被遺留下來。就像你在一個巨大的杯子裡不斷添加水滴，每一滴的位置都有隨機誤差，但只要這些誤差平均而言為零，水位最終會精確反映你真正倒入的水量。

### 2.3 假設 MLR.4'（Zero Covariance）的定義與意義

在證明一致性時，其實**不需要**使用完整的 MLR.4（條件期望為零假設），只需要一個更弱的條件即可：

> **假設 MLR.4'（Zero Covariance / 零共變異數假設）**
> $$E[u] = 0 \qquad \text{且} \qquad \text{Cov}(X_j, u) = E[X_j u] = 0, \quad \forall j = 1, 2, \dots, k$$

### MLR.4 vs MLR.4' 比較表

| 比較項目 | MLR.4（零條件平均） | MLR.4'（零共變異數） |
|:---|:---|:---|
| **數學表示** | $E[u \mid X_1, \dots, X_k] = 0$ | $E[u] = 0$ 且 $\text{Cov}(X_j, u) = 0, \; \forall j$ |
| **強度** | **較強**（嚴格外生性） | **較弱**（僅排除線性相關） |
| **邏輯關係** | MLR.4 $\implies$ MLR.4'（反之不成立） | MLR.4' $\not\!\implies$ MLR.4 |
| **保證不偏性？** | ✅ 是（有限樣本不偏） | ❌ 否（不保證有限樣本不偏） |
| **保證一致性？** | ✅ 是 | ✅ 是 |
| **保證 $E[Y \mid X]$ 線性？** | ✅ 是（結合 MLR.1） | ❌ 否（CEF 可能非線性） |
| **容許的情形** | 嚴格要求 $u$ 與 $X$ 完全獨立（在條件意義下） | 容許 $u$ 與 $X$ 存在非線性相關，只要線性相關為零 |

> **直觀說明**
> MLR.4 要求「在已知 $X$ 的任何取值下，$u$ 的平均值都是零」——這是一個非常嚴格的條件，它排除了 $u$ 與 $X$ 之間的任何關聯（線性的或非線性的）。而 MLR.4' 只要求「$u$ 與 $X$ 之間沒有線性相關」，容許它們之間存在某些非線性的依賴關係。就像考試作弊：MLR.4 要求你完全沒有看過答案（包括偷瞄、暗號、甚至猜測），而 MLR.4' 只要求你和答案之間沒有直接的抄寫管道（但你可能透過其他間接方式有所了解）。

### 2.4 弱大數法則（WLLN）定理

> **定理：弱大數法則（Weak Law of Large Numbers, WLLN）**
> 若 $Y_i \in \mathbb{R}^k$ 為 i.i.d. 隨機向量，$h(\mathbf{y}): \mathbb{R}^k \to \mathbb{R}^q$ 為可測函數，且 $E\|h(\mathbf{Y})\| < \infty$，則當 $n \to \infty$ 時：
> $$\hat{\mu}_n \equiv \frac{1}{n}\sum_{i=1}^n h(\mathbf{Y}_i) \xrightarrow{p} E[h(\mathbf{Y})] \equiv \mu$$

**特殊情形**：當 $h(y) = y$（恆等函數），$k = q = 1$ 時：

$$\bar{Y}_n \equiv \frac{1}{n}\sum_{i=1}^n Y_i \xrightarrow{p} E[Y]$$

**樣本動差收斂的典型範例**：

| 條件 | 樣本動差 | 收斂至 |
|:---|:---|:---|
| $E[Y^2] < \infty$ | $\frac{1}{n}\sum_{i=1}^n Y_i^2$ | $\xrightarrow{p} E[Y^2]$ |
| $E\|Y\|^m < \infty$ | $\frac{1}{n}\sum_{i=1}^n \|Y_i\|^m$ | $\xrightarrow{p} E\|Y\|^m$ |
| $E[\exp(Y)] < \infty$ | $\frac{1}{n}\sum_{i=1}^n \exp(Y_i)$ | $\xrightarrow{p} E[\exp(Y)]$ |
| $E[\log(Y)] < \infty$ | $\frac{1}{n}\sum_{i=1}^n \log(Y_i)$ | $\xrightarrow{p} E[\log(Y)]$ |

> **直觀說明**
> WLLN 是整個漸近理論的第一塊基石。它告訴我們一個簡單但深刻的道理：只要抽樣是獨立同分配的，而且我們計算的量存在有限的母體期望值，那麼**樣本平均最終會收斂到母體平均**。這就像你不斷投擲一枚公正硬幣，正面比例最終會趨近 50%——個別投擲有隨機性，但大量累積後規律就會浮現。

### 2.5 一致性證明的完整推導

我們現在嚴格證明定理 5.1 中 (*) 式所述的收斂，即：

$$\frac{\widehat{\text{Cov}}(X, u)}{\widehat{\text{Var}}(X)} = \frac{\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X}) u_i}{\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2} \xrightarrow{p} \frac{\text{Cov}(X, u)}{\text{Var}(X)}$$

#### 步驟 1：處理分子 $\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X}) u_i$

將 $\frac{n-1}{1}$ 乘除技巧改寫為：

$$\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X}) u_i = \frac{n}{n-1} \cdot \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X}) u_i$$

將 $X_i - \bar{X}$ 拆解為 $(X_i - \mu_X) + (\mu_X - \bar{X})$：

$$\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X}) u_i = \frac{1}{n}\sum_{i=1}^n (X_i - \mu_X) u_i + \frac{1}{n}\sum_{i=1}^n (\mu_X - \bar{X}) u_i$$

**第一項**：由 WLLN，

$$\frac{1}{n}\sum_{i=1}^n (X_i - \mu_X) u_i \xrightarrow{p} E[(X - \mu_X) u] = \text{Cov}(X, u)$$

**第二項**：

$$\frac{1}{n}\sum_{i=1}^n (\mu_X - \bar{X}) u_i = (\mu_X - \bar{X}) \cdot \bar{u}$$

由 WLLN，$\bar{X} \xrightarrow{p} \mu_X$，故 $(\mu_X - \bar{X}) \xrightarrow{p} 0$；同時 $\bar{u} \xrightarrow{p} E[u] = 0$。因此乘積 $\xrightarrow{p} 0$。

又 $\frac{n}{n-1} \to 1$，故綜合可得：

$$\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X}) u_i \xrightarrow{p} \text{Cov}(X, u)$$

#### 步驟 2：處理分母 $\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2$

$$\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2 = \frac{n}{n-1} \cdot \frac{1}{n}\left(\sum_{i=1}^n X_i^2 - n\bar{X}^2\right)$$

分別處理：

- 由 WLLN：$\frac{1}{n}\sum_{i=1}^n X_i^2 \xrightarrow{p} E[X^2]$
- 由 WLLN 與連續映射定理：$\bar{X}^2 \xrightarrow{p} (E[X])^2 = \mu_X^2$
- 因此：$\frac{1}{n}\left(\sum_{i=1}^n X_i^2 - n\bar{X}^2\right) \xrightarrow{p} E[X^2] - \mu_X^2 = \text{Var}(X)$
- 乘以 $\frac{n}{n-1} \to 1$，得：

$$\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2 \xrightarrow{p} \text{Var}(X)$$

#### 步驟 3：合併分子與分母

由 Slutsky 定理（概率極限的商等於商的概率極限，前提是分母不收斂至零）：

$$\frac{\widehat{\text{Cov}}(X, u)}{\widehat{\text{Var}}(X)} \xrightarrow{p} \frac{\text{Cov}(X, u)}{\text{Var}(X)}$$

因此在 MLR.4'（$\text{Cov}(X, u) = 0$）下：

$$\text{plim}(\hat{\beta}_1) = \beta_1 + \frac{\text{Cov}(X, u)}{\text{Var}(X)} = \beta_1 + \frac{0}{\text{Var}(X)} = \beta_1 \qquad \blacksquare$$

> **直觀說明**
> 整個一致性證明的骨架非常清晰：OLS 估計量 = 真值 + 噪音比值。噪音比值的分子是「$X$ 與 $u$ 的樣本共變異數」，分母是「$X$ 的樣本變異數」。WLLN 保證這兩個樣本量在大樣本下分別收斂到母體量，而外生性假設（$\text{Cov}(X,u) = 0$）讓分子的母體量為零，於是噪音比值趨近零，估計量就趨近真值。

### 2.6 Granger 名言

> *"If you can't get it right as $n$ goes to infinity, you shouldn't be in this business."*
> — Clive W. J. Granger，引述於 Wooldridge (2025, p. 168)

一致性是一個估計量**最低限度**應該具備的性質。如果一個估計量連在樣本量趨近無窮時都無法收斂到真值，那它就完全不值得信賴。

---

## 3. OLS 作為最佳線性近似（Best Linear Approximation）

### 3.1 MLR.1 & MLR.4 保證 CEF 是線性的

在前面幾個單元中，我們在 MLR.1（$Y = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k + u$）與 MLR.4（$E[u \mid X_1, \dots, X_k] = 0$）同時成立的條件下，可以推出條件期望函數（CEF）是線性的：

$$E[Y \mid X_1, \dots, X_k] = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k$$

這意味著 OLS 估計的正是母體真實的條件期望函數。

### 3.2 MLR.4' 下 OLS 只是最佳線性近似

然而，當我們只假設較弱的 MLR.4'（$E[u] = 0$，$\text{Cov}(X_j, u) = 0$）時，**不再保證 $E[Y \mid X]$ 是線性的**。真實的條件期望函數可能是高度非線性的曲面。

此時，OLS 的角色從「正確估計線性 CEF」退化為「在所有線性函數中，找到與真實 CEF 最接近的一個」。

### 3.3 最小化 $E[(Y - b_0 - b_1 X)^2]$ 推導

以 SLR 為例，我們要找到使母體均方誤差最小的線性函數係數 $(b_0, b_1)$：

$$(\beta_0, \beta_1) = \arg\min_{b_0, b_1} E\left[(Y - b_0 - b_1 X)^2\right]$$

注意，即使 $E[Y \mid X]$ 是非線性的，這個最佳化問題依然有解。將目標函數改寫：

$$E\left[(Y - b_0 - b_1 X)^2\right] = E\left[(E[Y \mid X] - b_0 - b_1 X)^2\right] + E\left[\text{Var}(Y \mid X)\right]$$

其中第二項不含 $(b_0, b_1)$，因此最佳化等價於：

$$\min_{b_0, b_1} E\left[(E[Y \mid X] - b_0 - b_1 X)^2\right]$$

#### 步驟 1：對 $b_0$ 取一階條件

$$\frac{\partial}{\partial b_0} E\left[(Y - b_0 - b_1 X)^2\right] = -2E[Y - b_0 - b_1 X] = 0$$

$$\implies E[Y] = b_0 + b_1 E[X] \implies b_0 = E[Y] - b_1 E[X]$$

#### 步驟 2：對 $b_1$ 取一階條件

$$\frac{\partial}{\partial b_1} E\left[(Y - b_0 - b_1 X)^2\right] = -2E[X(Y - b_0 - b_1 X)] = 0$$

$$\implies E[XY] = b_0 E[X] + b_1 E[X^2]$$

#### 步驟 3：代入 $b_0 = E[Y] - b_1 E[X]$

$$E[XY] = (E[Y] - b_1 E[X]) E[X] + b_1 E[X^2]$$

$$E[XY] = E[X]E[Y] - b_1 (E[X])^2 + b_1 E[X^2]$$

$$E[XY] - E[X]E[Y] = b_1 \left(E[X^2] - (E[X])^2\right)$$

$$\text{Cov}(X, Y) = b_1 \cdot \text{Var}(X)$$

#### 步驟 4：解出 $\beta_1$

$$\beta_1 = \frac{\text{Cov}(X, Y)}{\text{Var}(X)}, \qquad \beta_0 = E[Y] - \beta_1 E[X]$$

> **直觀說明**
> 即使真實的 $E[Y \mid X]$ 是一條彎彎曲曲的曲線（例如對數、指數或更複雜的形狀），OLS 仍然會努力畫出「最接近這條曲線的一條直線」。這條直線就是 $\beta_0 + \beta_1 X$，而衡量「接近程度」的標準就是均方誤差。所以在 MLR.4' 下，OLS 的 $\beta_1$ 依然有明確的母體意義：它是 $Y$ 對 $X$ 的**最佳線性近似斜率**，反映了 $X$ 每增加一單位時，$Y$ 平均而言最接近的線性變動幅度。

---

## 4. 遺漏變數偏誤的漸近版本（Asymptotic OVB）

### 4.1 有限樣本 OVB 回顧

在 [[Unit5_多元線性迴歸估計整理]] 中，我們推導了有限樣本下的遺漏變數偏誤（OVB）公式。設真實模型為：

$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + u$$

若遺漏 $X_2$ 而只做短迴歸 $Y = \tilde{\beta}_0 + \tilde{\beta}_1 X_1 + v$（其中 $v = \beta_2 X_2 + u$），則有限樣本下的 OVB 公式為：

$$\tilde{\beta}_1 = \hat{\beta}_1 + \hat{\beta}_2 \tilde{\delta}_1$$

取條件期望值（在 MLR.1–4 下，$E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1$，$E[\hat{\beta}_2 \mid \mathbf{X}] = \beta_2$）：

$$E[\tilde{\beta}_1 \mid \mathbf{X}] = \beta_1 + \beta_2 \tilde{\delta}_1$$

其中 $\tilde{\delta}_1 = \frac{\sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i2}}{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2}$ 是 $X_2$ 對 $X_1$ 的輔助迴歸樣本斜率。

### 4.2 漸近 OVB 推導

在更弱的假設 MLR.4'（$\text{Cov}(X_j, u) = 0$）下，我們可以推導出漸近版的 OVB。

短迴歸估計量 $\tilde{\beta}_1$ 的概率極限為：

$$\text{plim}(\tilde{\beta}_1) = \beta_1 + \frac{\text{Cov}(X_1, v)}{\text{Var}(X_1)}$$

#### 步驟 1：展開 $\text{Cov}(X_1, v)$

新的誤差項為 $v = \beta_2 X_2 + u$，因此：

$$\text{Cov}(X_1, v) = \text{Cov}(X_1, \beta_2 X_2 + u)$$

#### 步驟 2：利用共變異數的線性性質

$$\text{Cov}(X_1, \beta_2 X_2 + u) = \beta_2 \text{Cov}(X_1, X_2) + \text{Cov}(X_1, u)$$

#### 步驟 3：代入 MLR.4' 條件

由 MLR.4'，$\text{Cov}(X_1, u) = 0$，故：

$$\text{Cov}(X_1, v) = \beta_2 \text{Cov}(X_1, X_2)$$

#### 步驟 4：代回概率極限

$$\text{plim}(\tilde{\beta}_1) = \beta_1 + \frac{\beta_2 \text{Cov}(X_1, X_2)}{\text{Var}(X_1)} = \beta_1 + \beta_2 \cdot \underbrace{\frac{\text{Cov}(X_1, X_2)}{\text{Var}(X_1)}}_{\equiv \delta_1}$$

$$\boxed{\text{plim}(\tilde{\beta}_1) = \beta_1 + \beta_2 \delta_1}$$

其中 $\delta_1 = \frac{\text{Cov}(X_1, X_2)}{\text{Var}(X_1)}$ 是 $X_2$ 對 $X_1$ 做母體迴歸的斜率。漸近 OVB 為 $\beta_2 \delta_1$。

### 4.3 有限樣本 vs 漸近 OVB 比較表

| 比較項目 | 有限樣本 OVB | 漸近 OVB |
|:---|:---|:---|
| **結果** | $E[\tilde{\beta}_1 \mid \mathbf{X}] = \beta_1 + \beta_2 \tilde{\delta}_1$ | $\text{plim}(\tilde{\beta}_1) = \beta_1 + \beta_2 \delta_1$ |
| **偏誤項** | $\beta_2 \tilde{\delta}_1$（**樣本**輔助迴歸斜率） | $\beta_2 \delta_1$（**母體**輔助迴歸斜率） |
| **所需假設** | MLR.1–4（完整外生性） | MLR.1–4'（零共變異數） |
| **陳述方式** | 期望值偏離真值（$E[\tilde{\beta}_1] \neq \beta_1$） | 概率極限偏離真值（$\text{plim}(\tilde{\beta}_1) \neq \beta_1$） |
| **不一致性** | 不偏性失敗（Biased） | 一致性失敗（Inconsistent） |
| **$\delta$ 的本質** | $\tilde{\delta}_1$ 是隨機的（依賴樣本） | $\delta_1$ 是固定的母體參數 |

> **直觀說明**
> 有限樣本 OVB 和漸近 OVB 在本質上說的是同一件事：遺漏了一個重要變數，你的估計就會偏掉。差別在於語言：有限樣本版本用「期望值」（重複抽樣的平均），漸近版本用「概率極限」（大樣本下的收斂值）。漸近版本的優勢在於它只需要較弱的假設（MLR.4' 而非 MLR.4），而且偏誤項 $\delta_1$ 是一個乾淨的母體量，不再依賴特定樣本。更重要的是，漸近 OVB 告訴我們：**偏誤不會因為加大樣本量而消失**——它是結構性的，不是抽樣噪音。

---

## 5. OLS 的漸近常態性（Asymptotic Normality）

### 5.1 中央極限定理（CLT）完整陳述

> **定理：中央極限定理（Central Limit Theorem, CLT）**
> 假設 $Y_1, Y_2, \dots, Y_n$ 為 i.i.d. 隨機變數，且 $E[Y_i] = \mu$，$\text{Var}(Y_i) = \sigma^2 < \infty$。則當 $n \to \infty$ 時：
> $$\frac{\bar{Y}_n - \mu}{\sigma / \sqrt{n}} \xrightarrow{d} N(0, 1) \qquad \Longleftrightarrow \qquad \sqrt{n}(\bar{Y}_n - \mu) = \frac{1}{\sqrt{n}}\sum_{i=1}^n (Y_i - \mu) \xrightarrow{d} N(0, \sigma^2)$$

> **直觀說明**
> CLT 是整個統計學中最神奇的定理之一：不管原始資料 $Y_i$ 的分配長什麼模樣（可能是偏態、雙峰、離散的），只要樣本量 $n$ 夠大，樣本平均的分配就會趨近於鐘形的常態分配。唯一的要求是變異數有限。這就像你把各種形狀的石頭不斷堆疊——個別石頭奇形怪狀，但堆得夠多之後，整體輪廓自然趨近平滑的鐘形曲線。

### 5.2 SLR 應用推導

我們以 SLR 為例，推導 $\hat{\beta}_1$ 的漸近常態性。

由前面的推導，我們知道：

$$\hat{\beta}_1 - \beta_1 = \frac{\sum_{i=1}^n (X_i - \bar{X}) u_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

#### 步驟 1：乘以 $\sqrt{n}$ 做標準化

$$\sqrt{n}(\hat{\beta}_1 - \beta_1) = \frac{\frac{1}{\sqrt{n}}\sum_{i=1}^n (X_i - \bar{X}) u_i}{\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2}$$

#### 步驟 2：分析分母

由 2.5 節步驟 2 的結果：

$$\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2 \xrightarrow{p} \text{Var}(X)$$

#### 步驟 3：分析分子

$$\frac{1}{\sqrt{n}}\sum_{i=1}^n (X_i - \bar{X}) u_i$$

注意 $(X_i - \bar{X}) u_i$ 的行為近似於 $(X_i - \mu_X) u_i$（因為 $\bar{X} \xrightarrow{p} \mu_X$）。由 CLT：

$$\frac{1}{\sqrt{n}}\sum_{i=1}^n (X_i - \mu_X) u_i \xrightarrow{d} N\left(0, E[(X_i - \mu_X)^2 u_i^2]\right)$$

其中平均值為零（因為 $E[(X_i - \mu_X) u_i] = \text{Cov}(X, u) = 0$），漸近變異數為：

$$E[(X_i - \mu_X)^2 u_i^2]$$

在 MLR.5（同質變異數 $E[u^2 \mid X] = \sigma^2$）下：

$$E[(X_i - \mu_X)^2 u_i^2] = E\left[(X_i - \mu_X)^2 E[u_i^2 \mid X_i]\right] = \sigma^2 E[(X_i - \mu_X)^2] = \sigma^2 \text{Var}(X)$$

因此：

$$\frac{1}{\sqrt{n}}\sum_{i=1}^n (X_i - \bar{X}) u_i \xrightarrow{d} N(0, \sigma^2 \text{Var}(X))$$

#### 步驟 4：合併分子與分母

由 Slutsky 定理（漸近常態隨機變數除以收斂至常數的隨機變數，仍為漸近常態）：

$$\sqrt{n}(\hat{\beta}_1 - \beta_1) = \frac{\frac{1}{\sqrt{n}}\sum_{i=1}^n (X_i - \bar{X}) u_i}{\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2} \xrightarrow{d} \frac{N(0, \sigma^2 \text{Var}(X))}{\text{Var}(X)} = N\left(0, \frac{\sigma^2}{\text{Var}(X)}\right)$$

$$\boxed{\sqrt{n}(\hat{\beta}_1 - \beta_1) \xrightarrow{d} N\left(0, \frac{\sigma^2}{\text{Var}(X)}\right)}$$

> **直觀說明**
> 這個推導告訴我們：即使沒有常態分配假設（MLR.6），只要 MLR.1–5 成立且 $n$ 夠大，$\hat{\beta}_1$ 的抽樣分配就會**近似常態**。漸近變異數 $\sigma^2 / \text{Var}(X)$ 的結構很直觀：誤差越大（$\sigma^2$ 越大）估計越不精準，$X$ 的變異越大（$\text{Var}(X)$ 越大）估計越精準——因為更大的 $X$ 變異提供了更多「槓桿」來識別斜率。

### 5.3 Theorem 5.2 完整陳述

> **定理 5.2（OLS 估計量的漸近常態性）**
> 在假設 **MLR.1 至 MLR.5** 成立下，當 $n \to \infty$：

#### 第 (1) 部分：漸近常態分配

$$\sqrt{n}(\hat{\beta}_j - \beta_j) \xrightarrow{d} N\left(0, \frac{\sigma^2}{a_j^2}\right), \qquad a_j^2 = \text{Var}(X_j)(1 - \varrho_j^2)$$

其中：
- $\sigma^2 / a_j^2$ 是 $\sqrt{n}(\hat{\beta}_j - \beta_j)$ 的**漸近變異數（Asymptotic Variance）**。
- $\varrho_j^2$ 是**母體 $R^2$**（Population R-squared），來自輔助迴歸 $X_j = \alpha_0 + \sum_{\ell=1, \ell \neq j}^k \alpha_\ell X_\ell + r_j$：
  $$\varrho_j^2 = \frac{\text{Var}(\boldsymbol{\alpha}' \mathbf{X}_{-j})}{\text{Var}(X_j)} = 1 - \frac{\text{Var}(r_j)}{\text{Var}(X_j)}$$

#### 第 (2) 部分：$\hat{\sigma}^2$ 的一致性

$$\text{plim}(\hat{\sigma}^2) = \sigma^2 \qquad \text{且} \qquad \text{plim}(\hat{\sigma}) = \sigma$$

**完整證明**（以 SLR 為例）：

##### 步驟 1：展開 $\hat{u}_i$

$$\hat{u}_i = Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i = (u_i - \bar{u}) + (X_i - \bar{X})(\beta_1 - \hat{\beta}_1)$$

其中 $\bar{u} = \bar{Y} - \hat{\beta}_0 - \hat{\beta}_1 \bar{X}$。更精確地說，將 $Y_i = \beta_0 + \beta_1 X_i + u_i$ 代入 $\hat{u}_i = Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i$：

$$\hat{u}_i = (\beta_0 - \hat{\beta}_0) + (\beta_1 - \hat{\beta}_1) X_i + u_i$$

利用 $\hat{\beta}_0 = \bar{Y} - \hat{\beta}_1 \bar{X}$ 和 $\bar{Y} = \beta_0 + \beta_1 \bar{X} + \bar{u}$：

$$\hat{u}_i = (u_i - \bar{u}) + (\beta_1 - \hat{\beta}_1)(X_i - \bar{X})$$

##### 步驟 2：展開 $\hat{u}_i^2$ 並加總

$$\hat{u}_i^2 = (u_i - \bar{u})^2 + 2(\beta_1 - \hat{\beta}_1)(u_i - \bar{u})(X_i - \bar{X}) + (\beta_1 - \hat{\beta}_1)^2 (X_i - \bar{X})^2$$

$$\hat{\sigma}^2 = \frac{1}{n - k - 1}\sum_{i=1}^n \hat{u}_i^2 = \frac{n}{n - k - 1} \left[\frac{1}{n}\sum_{i=1}^n (u_i - \bar{u})^2 + 2(\beta_1 - \hat{\beta}_1) \frac{1}{n}\sum_{i=1}^n (u_i - \bar{u})(X_i - \bar{X}) + (\beta_1 - \hat{\beta}_1)^2 \frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2\right]$$

##### 步驟 3：逐項取概率極限

- $\frac{n}{n - k - 1} \xrightarrow{p} 1$

- **第一項**：$\frac{1}{n}\sum_{i=1}^n (u_i - \bar{u})^2 \xrightarrow{p} E[u^2] = \sigma^2$
  （因為 $\frac{1}{n}\sum u_i^2 \xrightarrow{p} E[u^2] = \sigma^2$，且 $\bar{u}^2 \xrightarrow{p} 0$）

- **第二項**：$(\beta_1 - \hat{\beta}_1) \xrightarrow{p} 0$（由一致性），而 $\frac{1}{n}\sum_{i=1}^n (u_i - \bar{u})(X_i - \bar{X}) \xrightarrow{p} E[uX] - E[u]E[X] = \text{Cov}(u, X) = 0$。故整項 $\xrightarrow{p} 0 \cdot 0 = 0$。

- **第三項**：$(\beta_1 - \hat{\beta}_1)^2 \xrightarrow{p} 0$，而 $\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2 \xrightarrow{p} \text{Var}(X) < \infty$。故整項 $\xrightarrow{p} 0 \cdot \text{Var}(X) = 0$。

##### 步驟 4：合併結果

$$\text{plim}(\hat{\sigma}^2) = 1 \cdot (\sigma^2 + 0 + 0) = \sigma^2$$

由連續映射定理：

$$\text{plim}(\hat{\sigma}) = \text{plim}\left(\sqrt{\hat{\sigma}^2}\right) = \sqrt{\text{plim}(\hat{\sigma}^2)} = \sqrt{\sigma^2} = \sigma \qquad \blacksquare$$

> **直觀說明**
> $\hat{\sigma}^2$ 的一致性證明告訴我們，殘差方差估計量之所以在大樣本下收斂到真正的誤差方差，是因為殘差 $\hat{u}_i$ 與真正的誤差 $u_i$ 之間的差異（由估計係數引起的）在大樣本下趨近於零。由於 $\hat{\beta}_j$ 一致地收斂到 $\beta_j$，殘差越來越像真正的誤差，所以殘差的樣本變異數也就越來越像誤差的母體變異數。

#### 第 (3) 部分：$t$ 統計量的漸近分配

$$t\text{-statistic} = \frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} = \frac{\sqrt{n}(\hat{\beta}_j - \beta_j)}{\sqrt{n} \cdot \text{se}(\hat{\beta}_j)} \xrightarrow{d} \frac{N(0, \sigma^2 / a_j^2)}{\sigma / a_j} = N(0, 1)$$

**完整推導**：

##### 步驟 1：分子的漸近分配

由 Theorem 5.2 (1)：

$$\sqrt{n}(\hat{\beta}_j - \beta_j) \xrightarrow{d} N\left(0, \frac{\sigma^2}{a_j^2}\right)$$

##### 步驟 2：分母的概率極限

$$\sqrt{n} \cdot \text{se}(\hat{\beta}_j) = \sqrt{n \cdot \widehat{\text{Var}}(\hat{\beta}_j \mid \mathbf{X})} = \sqrt{\frac{\hat{\sigma}^2}{\frac{1}{n} SST_j (1 - R_j^2)}}$$

由 Theorem 5.2 (2)，$\hat{\sigma}^2 \xrightarrow{p} \sigma^2$；由 WLLN，$\frac{1}{n} SST_j (1 - R_j^2) = \frac{1}{n}\sum_{i=1}^n \hat{r}_{ij}^2 \xrightarrow{p} \text{Var}(X_j)(1 - \varrho_j^2) = a_j^2$。因此：

$$\sqrt{n} \cdot \text{se}(\hat{\beta}_j) \xrightarrow{p} \sqrt{\frac{\sigma^2}{a_j^2}} = \frac{\sigma}{a_j}$$

##### 步驟 3：由 Slutsky 定理合併

$$t\text{-statistic} = \frac{\sqrt{n}(\hat{\beta}_j - \beta_j)}{\sqrt{n} \cdot \text{se}(\hat{\beta}_j)} \xrightarrow{d} \frac{N(0, \sigma^2 / a_j^2)}{\sigma / a_j} = N(0, 1) \qquad \blacksquare$$

> **直觀說明**
> $t$ 統計量之所以漸近服從標準常態分配，是因為分子 $\sqrt{n}(\hat{\beta}_j - \beta_j)$ 的漸近標準差恰好等於分母 $\sqrt{n} \cdot \text{se}(\hat{\beta}_j)$ 的概率極限值。由於 $\hat{\sigma}$ 一致地估計了 $\sigma$，「用估計的標準誤取代真正的標準差」這個動作在大樣本下不會改變統計量的分配——它仍然趨近標準常態。但需注意：在有限樣本（尤其 $n$ 較小）時，用 $\hat{\sigma}$ 取代 $\sigma$ 會引入額外的不確定性，這正是為什麼有限樣本下要用自由度較少的 $t$ 分配而非標準常態。

### 5.4 漸近變異數的一致估計

Theorem 5.2 (1) 給出的漸近變異數為：

$$\text{Avar}\left(\sqrt{n}(\hat{\beta}_j - \beta_j)\right) = \frac{\sigma^2}{\text{Var}(X_j)(1 - \varrho_j^2)}$$

此漸近變異數可由下式一致地估計：

$$\widehat{\text{Avar}}\left(\sqrt{n}(\hat{\beta}_j - \beta_j)\right) = \frac{\hat{\sigma}^2}{\frac{1}{n} SST_j (1 - R_j^2)}$$

進而：

$$\widehat{\text{Avar}}(\hat{\beta}_j) = \frac{\hat{\sigma}^2}{SST_j(1 - R_j^2)} = \widehat{\text{Var}}(\hat{\beta}_j \mid \mathbf{X})$$

這正是 Theorem 3.2 中的變異數公式！因此：

$$\text{漸近 se}(\hat{\beta}_j) \equiv \sqrt{\widehat{\text{avar}}(\hat{\beta}_j)} = \sqrt{\widehat{\text{Var}}(\hat{\beta}_j \mid \mathbf{X})} = \text{se}(\hat{\beta}_j)$$

### 5.5 $\text{se}(\hat{\beta}_j)$ 以 $1/\sqrt{n}$ 速率趨近零

$$\text{se}(\hat{\beta}_j) = \sqrt{\frac{\hat{\sigma}^2}{SST_j(1 - R_j^2)}} = \sqrt{\frac{\hat{\sigma}^2 / n}{\frac{1}{n}SST_j(1 - R_j^2)}} \xrightarrow{p} 0 \quad \text{以} \; \frac{1}{\sqrt{n}} \; \text{的速率}$$

其中 $\hat{\sigma}^2 \xrightarrow{p} \sigma^2$（常數），$\frac{1}{n}SST_j(1-R_j^2) \xrightarrow{p} a_j^2$（正的常數）。

相對地，$\sqrt{n} \cdot \text{se}(\hat{\beta}_j) \xrightarrow{p} \sigma / a_j$，這是一個正的常數。

> **直觀說明**
> 標準誤以 $1/\sqrt{n}$ 的速率縮小，這意味著如果你想讓估計精度翻倍（標準誤減半），你需要的樣本量不是增加一倍，而是增加四倍！這就是統計學中著名的「收益遞減法則」：前面幾百筆資料帶來巨大的精度提升，但再往後每多加幾百筆所能帶來的邊際改善就越來越小。

### 5.6 Example 5.2: Birth Weight Regression

使用 BWGHT 資料集估計嬰兒出生體重模型：

$$\widehat{\log(\text{BW})} = \hat{\beta}_{\text{cigs}} \times \text{cigarettes smoked per day} + \hat{\beta}_{fi} \times \log(\text{family income}) + \cdots$$

- 使用全部觀測值 $n = 1388$：$\text{se}(\hat{\beta}_{\text{cigs}}) = 0.00086$
- 使用前半觀測值 $n_1 = 694$：$\text{se}_1(\hat{\beta}_{\text{cigs}}) = 0.0013$

理論預測：當樣本大小翻倍時，標準誤應減少為原來的 $1/\sqrt{2} \approx 0.707$ 倍。

實際驗證：

$$\frac{\text{se}(\hat{\beta}_{\text{cigs}})}{\text{se}_1(\hat{\beta}_{\text{cigs}})} = \frac{0.00086}{0.0013} = 0.662 \approx 0.707$$

實際比值 $0.662$ 與理論預測 $0.707$ 非常接近，漂亮地驗證了 $1/\sqrt{n}$ 收斂速率的理論。

> **直觀說明**
> 這個實證範例是大樣本理論的一次漂亮驗證。理論告訴我們標準誤應該按 $1/\sqrt{n}$ 下降，實際資料也確實展現了這個規律。比值 $0.662$ 與 $0.707$ 之間的微小差異，來自於隨機抽樣變異以及兩個子樣本中 $\hat{\sigma}^2$ 和 $SST_j(1-R_j^2)$ 的些微不同。但整體趨勢完全吻合理論預測。

---

## 6. 漸近標準誤與大樣本推論（Asymptotic Inference）

### 6.1 術語的漸近重新解讀

當我們**不假設 MLR.6**（$u \mid \mathbf{X} \sim N(0, \sigma^2)$）時，前面在 [[Unit6_多元迴歸推論整理]] 中使用的所有推論工具都需要重新解讀：

| 工具 | 有限樣本（需 MLR.6） | 大樣本（僅需 MLR.1–5） |
|:---|:---|:---|
| $\text{se}(\hat{\beta}_j)$ | 標準誤（Standard Error） | **漸近標準誤**（Asymptotic Standard Error） |
| $t = \frac{\hat{\beta}_j - \beta_{j,0}}{\text{se}(\hat{\beta}_j)}$ | $t$ 統計量 $\sim t_{n-k-1}$（精確分配） | **漸近 $t$ 統計量** $\xrightarrow{d} N(0,1)$ |
| $F = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)}$ | $F$ 統計量 $\sim F_{q, n-k-1}$（精確分配） | $F$ 統計量 $\xrightarrow{d} \chi^2_q / q$ |

**核心訊息**：這些量的**計算公式完全相同**——唯一的差別在於它們只有大樣本的漸近正當性，而非有限樣本的精確正當性。

### 6.2 漸近分配結果

在 MLR.1–5 下，不需要 MLR.6，當 $n \to \infty$ 時：

$$t\text{-statistic} = \frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \xrightarrow{d} N(0, 1)$$

$$F\text{-statistic} = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)} \xrightarrow{d} \chi^2_q / q$$

### 6.3 漸近信賴區間建構

在大樣本下，$\hat{\beta}_j$ 的漸近 $100(1-\alpha)\%$ 信賴區間為：

$$\left[\hat{\beta}_j \pm z_{\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right]$$

例如，95% 漸近信賴區間：

$$\left[\hat{\beta}_j \pm 1.96 \cdot \text{se}(\hat{\beta}_j)\right]$$

> **直觀說明**
> 漸近推論的美妙之處在於：你使用的計算公式和有限樣本時完全一模一樣。唯一的差別是哲學上的：在有限樣本下，你可以自信地說「這個 $t$ 統計量精確服從 $t$ 分配」；在大樣本下，你只能說「這個 $t$ 統計量近似服從標準常態分配」。但只要 $n$ 夠大，這個近似就非常準確。而在實務中，計量經濟學家使用的軟體通常報告的就是同一組標準誤、$t$ 值和 $p$ 值。

---

## 7. 實務意涵（Practical Implications）

### 7.1 為何習慣使用 $t_{n-k-1}$ 和 $F_{q,n-k-1}$ 分配

從實務角度而言，以下兩個漸近收斂結果同時成立：

$$t\text{-statistic} \xrightarrow{d} N(0, 1) \qquad \text{且} \qquad t_{n-k-1} \xrightarrow{d} N(0, 1)$$

因此：

$$t\text{-statistic} \;\overset{a}{\sim}\; t_{n-k-1} \xrightarrow{d} N(0, 1)$$

類似地：

$$F\text{-statistic} \xrightarrow{d} \chi^2_q / q \qquad \text{且} \qquad F_{q,n-k-1} \xrightarrow{d} \chi^2_q / q$$

因此：

$$F\text{-statistic} \;\overset{a}{\sim}\; F_{q,n-k-1} \xrightarrow{d} \chi^2_q / q$$

### 7.2 使用 $t_{n-k-1}$ 和 $F_{q,n-k-1}$ 的三個理由

在實務中，計量經濟學家**習慣使用 $t_{n-k-1}$ 和 $F_{q,n-k-1}$ 分配**（而非直接使用 $N(0,1)$ 和 $\chi^2_q / q$）來查臨界值和 $p$ 值。這個慣例有三個堅實的理由：

| 理由 | 說明 |
|:---|:---|
| **理由 1：常態誤差下精確成立** | 若 MLR.6 成立（$u \mid \mathbf{X} \sim N(0, \sigma^2)$），則 $t \sim t_{n-k-1}$、$F \sim F_{q,n-k-1}$ 是**精確的**有限樣本分配，不是近似。 |
| **理由 2：非常態誤差下近似正確** | 若 MLR.6 不成立但 MLR.1–5 成立，$t_{n-k-1}$ 和 $F_{q,n-k-1}$ 分配仍然是未知的精確分配的**合理近似**，且近似品質隨 $n$ 增大而改善。 |
| **理由 3：臨界值較高，檢定更保守** | $t_{n-k-1}$ 分配的尾巴比 $N(0,1)$ **更厚**，因此在相同顯著水準下，$t_{n-k-1}$ 的臨界值**大於** $N(0,1)$ 的臨界值。 |

### 7.3 保守檢定（Conservative Testing）的概念

因為 $t_{n-k-1}$ 的臨界值 $> N(0,1)$ 的臨界值，使用 $t_{n-k-1}$ 分配意味著：

- **拒絕虛無假設的門檻更高**：你需要更極端的統計量值才能拒絕 $H_0$。
- **型一誤差率被壓低**：實際的型一誤差率低於名義顯著水準 $\alpha$。
- **檢定更加審慎（Prudent / Conservative）**：降低了錯誤拒絕真實虛無假設的風險。

同理，$F_{q,n-k-1}$ 的臨界值大於其極限分配 $\chi^2_q / q$ 的對應臨界值，使得 $F$ 檢定同樣更加保守。

例如，在 5% 顯著水準下：
- $N(0,1)$ 的雙尾臨界值 = $1.96$
- $t_{30}$ 的雙尾臨界值 = $2.042 > 1.96$
- $t_{120}$ 的雙尾臨界值 = $1.980 > 1.96$

> **直觀說明**
> 使用 $t_{n-k-1}$ 而非 $N(0,1)$，就像在法庭上選擇一個比較嚴格的法官：證據需要更充分才能定罪（拒絕 $H_0$）。這在統計學上被認為是一種**美德**，因為我們寧願保守一點（漏抓一些真正的效果），也不願冒進（錯誤地聲稱存在不存在的效果）。當 $n$ 很大時，$t_{n-k-1}$ 和 $N(0,1)$ 的差距微乎其微，但在 $n$ 較小時，使用 $t$ 分配能提供額外的安全邊際。

---

## 8. 總結核心架構圖

### 有限樣本 vs 大樣本性質完整對照表

| 比較項目 | 有限樣本性質（Finite-Sample） | 大樣本性質（Asymptotic） |
|:---|:---|:---|
| **所需假設** | MLR.1–4（不偏）；+MLR.5（BLUE）；+MLR.6（精確分配） | MLR.1–4'（一致）；+MLR.5（漸近常態） |
| **核心性質** | 不偏性：$E[\hat{\beta}_j] = \beta_j$ | 一致性：$\text{plim}(\hat{\beta}_j) = \beta_j$ |
| **分配結果** | $\hat{\beta}_j \mid \mathbf{X} \sim N(\beta_j, \text{Var}(\hat{\beta}_j))$（精確） | $\sqrt{n}(\hat{\beta}_j - \beta_j) \xrightarrow{d} N(0, \sigma^2/a_j^2)$（近似） |
| **$t$ 分配** | $t \sim t_{n-k-1}$（精確） | $t \xrightarrow{d} N(0,1)$（近似） |
| **$F$ 分配** | $F \sim F_{q,n-k-1}$（精確） | $F \xrightarrow{d} \chi^2_q/q$（近似） |
| **$\hat{\sigma}^2$** | $E[\hat{\sigma}^2] = \sigma^2$（不偏） | $\text{plim}(\hat{\sigma}^2) = \sigma^2$（一致） |
| **對常態假設的依賴** | 完全依賴 MLR.6 | 完全不需要 MLR.6 |
| **適用條件** | 任意 $n$，但需嚴格假設 | $n$ 足夠大時才適用 |
| **OVB 公式** | $E[\tilde{\beta}_1 \mid \mathbf{X}] = \beta_1 + \beta_2 \tilde{\delta}_1$ | $\text{plim}(\tilde{\beta}_1) = \beta_1 + \beta_2 \delta_1$ |
| **數學工具** | 條件期望、LIE | WLLN、CLT、Slutsky 定理 |

### 知識橋接

| 連結至 | 橋接內容 |
|:---|:---|
| [[Unit5_多元線性迴歸估計整理]] | 有限樣本 OVB 公式 → 漸近 OVB 公式；$\text{Var}(\hat{\beta}_j)$ 公式與漸近變異數一致估計的對應 |
| [[Unit6_多元迴歸推論整理]] | $t$ 檢定、$F$ 檢定的精確分配 → 漸近分配；信賴區間的建構從精確轉為漸近 |
| MLR.4 vs MLR.4' | 從嚴格外生性放寬到零共變異數，解鎖「最佳線性近似」解讀 |

### ASCII 知識架構圖

```
                     ┌──────────────────────────────────────┐
                     │     OLS 漸近理論（Asymptotics）      │
                     │          MLR.1 – MLR.5               │
                     └──────────────────┬───────────────────┘
                                        │
              ┌─────────────────────────┼─────────────────────────┐
              ▼                         ▼                         ▼
   ┌───────────────────┐    ┌────────────────────┐    ┌───────────────────┐
   │   WLLN（大數法則）│    │   CLT（中央極限）  │    │  Slutsky 定理     │
   │  樣本矩 →ᵖ 母體矩 │    │ 標準化和 →ᵈ N(0,1)│    │  收斂性的代數規則 │
   └────────┬──────────┘    └─────────┬──────────┘    └────────┬──────────┘
            │                         │                         │
            ▼                         ▼                         ▼
   ┌───────────────────┐    ┌────────────────────┐    ┌───────────────────┐
   │  一致性 (§2)      │    │  漸近常態性 (§5)   │    │  t,F 漸近分配(§6) │
   │ plim(β̂ⱼ) = βⱼ    │    │ √n(β̂ⱼ-βⱼ) →ᵈ N   │    │ t →ᵈ N(0,1)      │
   │ 僅需 MLR.1–4'     │    │ 需 MLR.1–5         │    │ F →ᵈ χ²/q        │
   └────────┬──────────┘    └─────────┬──────────┘    └────────┬──────────┘
            │                         │                         │
            ▼                         ▼                         ▼
   ┌───────────────────┐    ┌────────────────────┐    ┌───────────────────┐
   │ 漸近 OVB (§4)     │    │ plim(σ̂²)=σ² (§5.3)│    │ 保守檢定 (§7)     │
   │ plim(β̃₁)=β₁+β₂δ₁ │    │ se(β̂ⱼ) = O(1/√n)  │    │ t_{n-k-1} 臨界值  │
   │ 偏誤不隨 n 消失！ │    │                    │    │ > N(0,1) 臨界值   │
   └───────────────────┘    └────────────────────┘    └───────────────────┘
            │                         │                         │
            └─────────────────────────┼─────────────────────────┘
                                      ▼
                        ┌──────────────────────────┐
                        │  最佳線性近似 (§3)       │
                        │ MLR.4' 下 β₁=Cov(X,Y)/  │
                        │ Var(X) 仍有母體意義      │
                        └──────────────────────────┘

   ═══════════════════════ 知識橋接 ═══════════════════════

   Unit 5（估計）           Unit 6（推論）           Unit 7（漸近）
   ┌──────────┐           ┌──────────┐           ┌──────────┐
   │不偏性    │──────────►│精確 t/F  │──────────►│漸近 t/F  │
   │OVB 公式  │──────────►│信賴區間  │──────────►│漸近 CI   │
   │Var(β̂)   │──────────►│se(β̂)    │──────────►│漸近 se   │
   └──────────┘           └──────────┘           └──────────┘
   MLR.1–4 (→不偏)        +MLR.5 (→BLUE)         MLR.4' (→一致)
                          +MLR.6 (→精確分配)      +MLR.5 (→漸近常態)
```
