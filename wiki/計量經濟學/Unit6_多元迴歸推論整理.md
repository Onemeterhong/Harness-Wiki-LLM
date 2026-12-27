---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit6
aliases:
  - 多元迴歸推論
  - t檢定
  - F檢定
  - 信賴區間
up: "[[計量經濟學索引]]"
related: "[[Unit5_多元線性迴歸估計整理]]"
---

# Unit 6：多元迴歸分析——推論（Inference）概念整理

> **來源**：Introductory Econometrics I — Unit 6: Multiple Regression Analysis—Inference  
> Instructor: Jen-Che Liao｜National Chengchi University｜Oct 21, 2026  
> 參考教材：Wooldridge Chapter 4

---

## 目錄

1. [CLM 假設與 OLS 有限樣本分配](#1-clm-假設與-ols-有限樣本分配)
2. [單一係數 t 檢定（Testing H₀: βⱼ = c）](#2-單一係數-t-檢定testing-h₀-βⱼ--c)
3. [信賴區間（Confidence Intervals）](#3-信賴區間confidence-intervals)
4. [單一線性限制檢定（Testing a Single Linear Restriction）](#4-單一線性限制檢定testing-a-single-linear-restriction)
5. [F 檢定（F Tests for Multiple Linear Restrictions）](#5-f-檢定f-tests-for-multiple-linear-restrictions)
6. [迴歸結果報告（Reporting Regression Results）](#6-迴歸結果報告reporting-regression-results)
7. [總結核心架構圖](#7-總結核心架構圖)

---

## 1. CLM 假設與 OLS 有限樣本分配

在 [[Unit5_多元線性迴歸估計整理]] 中，我們建立了 MLR.1–MLR.5（高斯-馬可夫假設），足以保證 OLS 估計量的不偏性（Theorem 3.1）、變異數公式（Theorem 3.2）與 BLUE 性質（Theorem 3.4）。然而，要在**有限樣本**中進行精確的假設檢定與信賴區間推論，我們還需要一個額外的分配假設。

### 1.1 MLR.6（常態性假設）

> **假設 MLR.6（Normality）**  
> 誤差項在給定所有解釋變數的條件下，服從均值為 0、變異數為 $\sigma^2$ 的常態分配：
> $$u \mid X_1, \dots, X_k \sim N(0, \sigma^2)$$

由 MLR.1 可推得等價條件：

$$Y \mid X_1, \dots, X_k \sim N(\beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k, \;\sigma^2)$$

#### MLR.6 的結構分解

MLR.6 實際上**同時蘊含**了 MLR.4 與 MLR.5，外加常態分配的尾部形狀：

$$\text{MLR.6} = \underbrace{E[u \mid \mathbf{X}] = 0}_{\text{MLR.4（外生性）}} + \underbrace{\text{Var}(u \mid \mathbf{X}) = \sigma^2}_{\text{MLR.5（同質變異數）}} + \underbrace{\text{常態分配形狀}}_{\text{完整刻劃尾部行為}}$$

因此，MLR.6 是比 MLR.4 + MLR.5 更強的假設，它不僅規範了前兩個動差（均值與變異數），更完全確定了誤差項的整個條件分配。

### 1.2 古典線性模型（CLM）假設

> **定義**：當 MLR.1 至 MLR.6 六項假設同時成立時，稱此模型為**古典線性模型（Classical Linear Model, CLM）**。

| 假設 | 名稱 | 內容 | 保證的性質 |
|:---:|:---|:---|:---|
| MLR.1 | 參數線性 | $Y = \beta_0 + \sum_{j=1}^k \beta_j X_j + u$ | 模型可識別 |
| MLR.2 | 隨機抽樣 | $\{(\mathbf{X}_i, Y_i)\}_{i=1}^n$ 為 i.i.d. | 觀測值間誤差獨立 |
| MLR.3 | 無完全共線性 | $X$ 之間無完美線性關係 | OLS 解唯一存在 |
| MLR.4 | 外生性 | $E[u \mid \mathbf{X}] = 0$ | $\hat{\beta}_j$ 不偏（Theorem 3.1） |
| MLR.5 | 同質變異數 | $\text{Var}(u \mid \mathbf{X}) = \sigma^2$ | 變異數公式有效、BLUE（Theorem 3.2, 3.4） |
| **MLR.6** | **常態性** | $u \mid \mathbf{X} \sim N(0, \sigma^2)$ | **有限樣本精確 $t$ 分配與 $F$ 分配** |

> **直觀說明**  
> MLR.1–5 像是幫射箭選手訂定了訓練規範（瞄準公正、動作穩定），而 MLR.6 則是宣布：「每次射出的箭，偏差的散布嚴格呈鐘型常態分配。」有了這一條，我們才能在任意小的樣本（哪怕只有 30 筆資料）中精確計算出 $p$ 值與信賴區間，不需要依賴大樣本漸近理論。

---

### 1.3 Theorem 4.1：有限樣本下 $\hat{\beta}$ 的常態分配

> **定理 4.1（有限樣本常態分配, Finite-Sample Normality of OLS）**  
> 在 CLM 假設（MLR.1–6）下：
>
> **邊際常態分配（Marginal Normal Distribution）**：
> $$\hat{\beta}_j \mid \mathbf{X} \sim N\!\left(\beta_j, \;\text{Var}(\hat{\beta}_j)\right), \quad \forall j = 0, 1, \dots, k$$
>
> **聯合常態分配（Joint Normal Distribution）**：
> $$\hat{\boldsymbol{\beta}} \mid \mathbf{X} \sim N\!\left(\boldsymbol{\beta}, \;\text{Var}(\hat{\boldsymbol{\beta}})\right)$$
> 其中 $\hat{\boldsymbol{\beta}} = (\hat{\beta}_0, \hat{\beta}_1, \dots, \hat{\beta}_k)'$，$\text{Var}(\hat{\boldsymbol{\beta}})$ 是 $(k+1) \times (k+1)$ 的變異數-共變異數矩陣。

#### 完整推導

**步驟 1：**回顧 [[Unit5_多元線性迴歸估計整理]] 中的線性權重表示法。由 Partialling-Out 分析可知：

$$\hat{\beta}_j = \beta_j + \frac{\sum_{i=1}^n \hat{r}_{ij} u_i}{\sum_{i=1}^n \hat{r}_{ij}^2} = \beta_j + \sum_{i=1}^n w_{ij} u_i$$

其中 $w_{ij} = \hat{r}_{ij} / \sum_{i=1}^n \hat{r}_{ij}^2$ 是僅依賴自變數 $\mathbf{X}$ 的權重常數。

**步驟 2：**由 MLR.6，條件於 $\mathbf{X}$，各 $u_i$ 獨立且服從 $N(0, \sigma^2)$。因此 $\sum_{i=1}^n w_{ij} u_i$ 是**獨立常態隨機變數的線性組合**。

**步驟 3：**根據常態分配的封閉性質（獨立常態變數的線性組合仍為常態），有：

$$\hat{\beta}_j - \beta_j = \sum_{i=1}^n w_{ij} u_i \mid \mathbf{X} \sim N\!\left(0, \;\sigma^2 \sum_{i=1}^n w_{ij}^2\right)$$

**步驟 4：**由 [[Unit5_多元線性迴歸估計整理]] 中 Theorem 3.2 的推導，$\sigma^2 \sum_{i=1}^n w_{ij}^2 = \text{Var}(\hat{\beta}_j \mid \mathbf{X})$。故：

$$\hat{\beta}_j \mid \mathbf{X} \sim N\!\left(\beta_j, \;\text{Var}(\hat{\beta}_j)\right)$$

**步驟 5：**對聯合分配，整個向量 $\hat{\boldsymbol{\beta}} - \boldsymbol{\beta} = \mathbf{W}\mathbf{u}$，其中 $\mathbf{W}$ 為 $(k+1) \times n$ 權重矩陣，$\mathbf{u} \mid \mathbf{X} \sim N(\mathbf{0}, \sigma^2 \mathbf{I}_n)$。多元常態分配的線性轉換仍為多元常態：

$$\hat{\boldsymbol{\beta}} \mid \mathbf{X} \sim N\!\left(\boldsymbol{\beta}, \;\sigma^2 \mathbf{W}\mathbf{W}'\right) = N\!\left(\boldsymbol{\beta}, \;\text{Var}(\hat{\boldsymbol{\beta}})\right)$$

#### 重要備註

- 這些是**有限樣本（Finite-Sample / Exact）** 的分配結果，對**任何**樣本大小 $n$ 都精確成立。
- 在不假設常態性（即只用 MLR.1–5）的情況下，大樣本下可由中央極限定理獲得近似常態（見 Chapter 5 漸近理論）。

> **直觀說明**  
> OLS 估計量 $\hat{\beta}_j$ 本質上是母體誤差 $u_i$ 的加權總和。如果每一個 $u_i$ 都服從常態分配，那麼它們的加權總和自然也是常態分配——就像你把很多個鐘形分布疊加起來，得到的還是一個鐘形分布。這使得我們不需要等到樣本「夠大」才能做精確推論。

---

### 1.4 Theorem 4.2：標準化 $\hat{\beta}_j$ 的 $t$ 分配

> **定理 4.2（$t$ 分配, $t$-Distribution of Standardized OLS）**  
> 在 CLM 假設（MLR.1–6）下：
>
> $$\frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \sim t_{n-k-1}$$

這是從 Theorem 4.1 的「已知變異數標準化（$Z$ 統計量）」過渡到「未知變異數標準化（$t$ 統計量）」的關鍵橋樑。

#### 完整推導：$Z / \sqrt{\chi^2/(n-k-1)} = t$ 的過程

**步驟 1：由 Theorem 4.1 出發，構造標準常態**

由 Theorem 4.1，$\hat{\beta}_j \mid \mathbf{X} \sim N(\beta_j, \text{Var}(\hat{\beta}_j))$。標準化後得到標準常態：

$$Z \equiv \frac{\hat{\beta}_j - \beta_j}{\text{sd}(\hat{\beta}_j)} = \frac{\hat{\beta}_j - \beta_j}{\sqrt{\text{Var}(\hat{\beta}_j)}} \sim N(0, 1)$$

其中 $\text{sd}(\hat{\beta}_j) = \sqrt{\text{Var}(\hat{\beta}_j)} = \frac{\sigma}{\sqrt{SST_j(1-R_j^2)}}$ 是使用**真實** $\sigma$ 的標準差（已知母數，不可觀測）。

**步驟 2：回顧 $\hat{\sigma}^2$ 的抽樣分配**

在 CLM 假設下，可以證明：

$$(n - k - 1)\frac{\hat{\sigma}^2}{\sigma^2} = \frac{\sum_{i=1}^n \hat{u}_i^2}{\sigma^2} \sim \chi^2_{n-k-1}$$

且此 $\chi^2$ 統計量與 $\hat{\boldsymbol{\beta}}$（從而與 $Z$）**獨立**。這一獨立性結果是因為在常態性假設下，OLS 殘差所在的子空間與 $\hat{\boldsymbol{\beta}}$ 所在的子空間互相正交，而多元常態分配中的正交等價於獨立。

**步驟 3：構造 $t$ 統計量**

$t$ 分配的定義是：若 $Z \sim N(0,1)$ 且 $V \sim \chi^2_\nu$，且 $Z$ 與 $V$ 獨立，則：

$$\frac{Z}{\sqrt{V / \nu}} \sim t_\nu$$

令 $V = (n-k-1)\hat{\sigma}^2 / \sigma^2 \sim \chi^2_{n-k-1}$，$\nu = n - k - 1$，代入：

$$\frac{Z}{\sqrt{V/(n-k-1)}} = \frac{\displaystyle \frac{\hat{\beta}_j - \beta_j}{\sigma / \sqrt{SST_j(1-R_j^2)}}}{\displaystyle \sqrt{\frac{(n-k-1)\hat{\sigma}^2 / \sigma^2}{n-k-1}}}$$

**步驟 4：化簡分母**

$$\sqrt{\frac{(n-k-1)\hat{\sigma}^2 / \sigma^2}{n-k-1}} = \sqrt{\frac{\hat{\sigma}^2}{\sigma^2}} = \frac{\hat{\sigma}}{\sigma}$$

**步驟 5：合併分子與分母**

$$\frac{Z}{\sqrt{V/(n-k-1)}} = \frac{\hat{\beta}_j - \beta_j}{\sigma / \sqrt{SST_j(1-R_j^2)}} \times \frac{\sigma}{\hat{\sigma}} = \frac{\hat{\beta}_j - \beta_j}{\hat{\sigma} / \sqrt{SST_j(1-R_j^2)}}$$

**步驟 6：辨認標準誤**

注意到 $\text{se}(\hat{\beta}_j) = \hat{\sigma} / \sqrt{SST_j(1-R_j^2)}$，恰好就是用估計值 $\hat{\sigma}$ 替換真值 $\sigma$ 後的標準差估計。因此：

$$\frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} = \frac{Z}{\sqrt{\chi^2_{n-k-1} / (n-k-1)}} \sim t_{n-k-1}$$

證畢！

#### 為什麼自由度是 $n - k - 1$？

$\chi^2$ 分配的自由度 $n - k - 1$ 來自 OLS 殘差的自由維度：$n$ 筆殘差受到 $k + 1$ 個一階條件的約束，因此只剩 $n - k - 1$ 個自由方向。

> **直觀說明**  
> 標準常態 $Z$ 是「如果我們知道真實 $\sigma$ 的完美標準化統計量」，但現實中 $\sigma$ 未知，我們只好用 $\hat{\sigma}$ 去估計它。用估計值替代真值，會引入額外的不確定性——這使得分配的尾部變得更厚、更分散。$t$ 分配正好捕捉了這層額外的隨機性。當樣本夠大時，$\hat{\sigma} \approx \sigma$，$t$ 分配就越來越接近標準常態。

---

## 2. 單一係數 t 檢定（Testing H₀: βⱼ = c）

### 2.1 t 統計量（t-ratio）的構建

考慮虛無假說 $H_0: \beta_j = c$（$c$ 為某個已知常數，常見情形為 $c = 0$）。由 Theorem 4.2，在 $H_0$ 為真時：

$$t_{\hat{\beta}_j} \equiv \frac{\hat{\beta}_j - c}{\text{se}(\hat{\beta}_j)} \sim t_{n-k-1} \quad \text{under } H_0$$

此 $t$ 統計量衡量的是「估計值與假設值之間的距離，以標準誤為單位來度量」。

#### 範例：對數工資方程式

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{educ} + \beta_2 \text{exper} + \beta_3 \text{tenure} + u$$

檢定 $H_0: \beta_1 = 0$（教育在控制工作經驗與年資後對工資無影響）：

$$t_{\hat{\beta}_1} = \frac{\hat{\beta}_1 - 0}{\text{se}(\hat{\beta}_1)} \sim t_{n-4} \quad \text{under } H_0$$

此處自由度為 $n - 4$，因為模型有 $k = 3$ 個斜率參數加上 1 個截距。

> **直觀說明**  
> $t$ 統計量本質上問的是：「估計出的係數離零（或離假設值 $c$）有多遠？遠到不太可能是抽樣隨機波動就能造成的嗎？」如果 $|t|$ 很大，代表估計值離假設值非常遠（以標準誤為尺），我們就有理由懷疑 $H_0$ 是錯的。

---

### 2.2 拒絕規則：雙尾、右尾、左尾

令 $T \sim t_{n-k-1}$ 為虛無分配下的隨機變數，$t$ 為觀測到的統計量實現值，$q_\alpha$ 為 $t_{n-k-1}$ 分配的第 $\alpha$ 分位數。

| 假設組合 | $H_0$ | $H_1$ | 拒絕規則（$T$ 法則） | $p$ 值計算 |
|:---|:---:|:---:|:---|:---|
| **雙尾檢定** | $\beta_j = c$ | $\beta_j \neq c$ | $\lvert t \rvert > q_{1-\alpha/2}$ | $P(\lvert T \rvert \ge \lvert t \rvert \mid H_0)$ |
| **右尾檢定** | $\beta_j \le c$ | $\beta_j > c$ | $t > q_{1-\alpha}$ | $P(T \ge t \mid H_0)$ |
| **左尾檢定** | $\beta_j \ge c$ | $\beta_j < c$ | $t < q_\alpha$ | $P(T \le t \mid H_0)$ |

**常用顯著水準**：$\alpha = 1\%, 5\%, 10\%$。

#### 範例：College GPA

檢定 $H_0: \beta_1 = 0$ vs $H_1: \beta_1 \neq 0$，觀測值 $t = 3.17$，自由度為 $n - k - 1 = 25$。

此時 $q_{0.975} = 2.06$（$t_{25}$ 的 97.5 百分位）。由於 $|3.17| > 2.06$，故在 $\alpha = 5\%$ 下拒絕 $H_0$。

#### 檢定結果的詮釋

- **拒絕 $H_0$**：提供了**反對** $H_0$ 的統計證據，$\hat{\beta}_j$ 在統計上顯著異於 $c$。
- **無法拒絕 $H_0$**：表示證據**不足以**反對 $H_0$。注意：這**不代表** $H_0$ 為真，只是無法排除它。

> **直觀說明**  
> 雙尾檢定問的是：「$\hat{\beta}_j$ 偏離 $c$ 夠大嗎？不管往哪個方向？」右尾檢定只在乎「估計值是否顯著大於 $c$」，左尾反之。選擇哪種取決於你的經濟理論預期——例如「教育報酬率應該為正」就用右尾。

---

### 2.3 p 值的嚴格定義與計算

#### 嚴格定義

> **定義（$p$ 值）**  
> $p$ 值是**在虛無假說 $H_0$ 為真的條件下**，觀測到「至少與當前 $t$ 統計量一樣極端」的檢定結果的機率。

以右尾檢定為例，令 $t$ 為觀測到的 $t$ 統計量實現值：

$$p\text{-value} = P(T \ge t \mid H_0) = 1 - G_0(t)$$

其中 $G_0$ 為 $T$ 在 $H_0$ 下的累積分配函數（即 $t_{n-k-1}$ 的 CDF）。

#### $p$ 值的等價決策規則

$$\text{拒絕 } H_0 \text{ 當 } t > q_{1-\alpha} \quad \iff \quad \text{拒絕 } H_0 \text{ 當 } p\text{-value} < \alpha$$

**推導**：

**步驟 1：**由 $t$ 法則，拒絕 $H_0$ 當且僅當 $t > q_{1-\alpha}$。

**步驟 2：**$G_0$ 是嚴格遞增函數（$t$ 分配有正密度），因此 $t > q_{1-\alpha}$ 等價於 $G_0(t) > G_0(q_{1-\alpha}) = 1 - \alpha$。

**步驟 3：**兩邊對 1 做減法，得 $1 - G_0(t) < \alpha$，即 $p\text{-value} < \alpha$。

---

### 2.4 $p$ 值在 $H_0$ 下服從 $\text{Unif}(0,1)$

> **命題**：若 $H_0$ 為真，則 $p\text{-value} = 1 - G_0(T) \sim \text{Unif}(0,1)$。

**推導**：

**步驟 1：**定義 $p$ 值為隨機變數 $p(T) = 1 - G_0(T)$，其中 $T \sim t_{n-k-1}$（在 $H_0$ 下）。

**步驟 2：**令 $U = G_0(T)$。由機率積分轉換（Probability Integral Transform），若 $T$ 有連續的 CDF $G_0$，則 $U = G_0(T) \sim \text{Unif}(0,1)$。

**步驟 3：**$p(T) = 1 - U$。若 $U \sim \text{Unif}(0,1)$，則 $1 - U \sim \text{Unif}(0,1)$（均勻分配關於 $1/2$ 的鏡射對稱性）。

**步驟 4：**故 $p\text{-value} \sim \text{Unif}(0,1)$ under $H_0$。

> **直觀說明**  
> 「$p$ 值在 $H_0$ 下是均勻分配」意味著：當 $H_0$ 為真時，$p$ 值掉在 $[0, 0.05]$ 之間的機率恰好是 5%，掉在 $[0, 0.01]$ 的機率恰好是 1%。這正是為什麼用「$p < \alpha$」作為拒絕門檻時，型一錯誤率精確等於 $\alpha$！如果 $p$ 值不是均勻分配，我們設定的顯著水準就不準了。

---

### 2.5 $p$ 值作為「最小拒絕顯著水準」的詮釋

> **詮釋**：$p$ 值是使得你**剛好可以拒絕** $H_0$ 的**最小顯著水準（Marginal / Smallest Significance Level）**。

具體而言：

- 對所有 $\alpha > p\text{-value}$：檢定**拒絕** $H_0$。
- 對所有 $\alpha < p\text{-value}$：檢定**無法拒絕** $H_0$。

**範例**：若 $p\text{-value} = 0.11$：
- 在 $\alpha = 15\%$ 下：$0.15 > 0.11$ → 拒絕 $H_0$。
- 在 $\alpha = 10\%$ 下：$0.10 < 0.11$ → 無法拒絕 $H_0$。
- 在 $\alpha = 5\%$ 下：$0.05 < 0.11$ → 無法拒絕 $H_0$。

> **直觀說明**  
> $p$ 值就像一張「通行證門檻」。假設你把顯著水準 $\alpha$ 想成一道門的高度，$p$ 值就是你的身高。當你的 $p$ 值比門低（$p < \alpha$），你就可以通過（拒絕 $H_0$）。$p$ 值本身告訴你：「你的證據有多強」——$p$ 值越小，反對 $H_0$ 的證據越有力。

---

## 3. 信賴區間（Confidence Intervals）

### 3.1 信賴區間的建構推導

信賴區間提供的是母數 $\beta_j$ 的**區間估計（Interval Estimate）**，而非僅僅一個點估計 $\hat{\beta}_j$。

**推導步驟**：

**步驟 1：**由 Theorem 4.2，在 CLM 假設下：

$$\frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \sim t_{n-k-1}$$

**步驟 2：**以 $1 - \alpha$ 的機率，$t$ 統計量落在第 $\alpha/2$ 分位數與第 $1-\alpha/2$ 分位數之間：

$$1 - \alpha = P\left(q_{\alpha/2} \le \frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \le q_{1-\alpha/2}\right)$$

**步驟 3：**利用 $t$ 分配的對稱性，$q_{\alpha/2} = -q_{1-\alpha/2}$，改寫為：

$$1 - \alpha = P\left(-q_{1-\alpha/2} \le \frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \le q_{1-\alpha/2}\right)$$

**步驟 4：**中間不等式三段同乘 $\text{se}(\hat{\beta}_j)$（正數）：

$$1 - \alpha = P\left(-q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j) \le \hat{\beta}_j - \beta_j \le q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right)$$

**步驟 5：**三段同減 $\hat{\beta}_j$ 後乘以 $-1$（不等號反轉）：

$$1 - \alpha = P\left(\hat{\beta}_j - q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j) \le \beta_j \le \hat{\beta}_j + q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right)$$

**結論**：$\beta_j$ 的 $(1-\alpha) \times 100\%$ 信賴區間為：

$$\text{CI}_{1-\alpha}(\beta_j) = \left[\hat{\beta}_j - q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j), \;\; \hat{\beta}_j + q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right]$$

> **直觀說明**  
> 信賴區間的正確解讀是：「如果我們重複抽樣無數次，每次都依此方法建構 CI，那麼有 $(1-\alpha) \times 100\%$ 的 CI 會包含真實母數 $\beta_j$。」它不是說「$\beta_j$ 有 $(1-\alpha)$ 的機率在這個區間裡」——因為 $\beta_j$ 是固定（但未知）的常數，不是隨機變數。

---

### 3.2 經驗法則（Rule of Thumb）

| 條件 | $t$ 分配近似 | $q_{0.975}$ 近似值 | 95% CI 近似公式 |
|:---|:---|:---:|:---|
| $n - k - 1 > 50$ | $t_{50}$ 以上 | $\approx 2$ | $\hat{\beta}_j \pm 2 \cdot \text{se}(\hat{\beta}_j)$ |
| $n - k - 1 > 120$ | $\approx N(0,1)$ | $\approx 1.96$ | $\hat{\beta}_j \pm 1.96 \cdot \text{se}(\hat{\beta}_j)$ |

> **直觀說明**  
> 自由度越大，$\hat{\sigma}$ 估計 $\sigma$ 越精確，$t$ 分配的尾巴就越薄、越趨近標準常態。實務上，大部分計量經濟學的應用資料集都有超過 120 筆觀測，因此「$\hat{\beta}_j \pm 2 \times \text{se}$」是一個快速且相當準確的 95% 信賴區間心算法。

---

### 3.3 CI 失效的三大條件

信賴區間的有效性依賴 CLM 假設 MLR.1–6。當以下任一條件成立時，CI **不再有效**：

| 失效條件 | 被違反的假設 | 導致的問題 |
|:---|:---|:---|
| **1. 遺漏重要且相關的變數（OVB）** | MLR.4 被破壞 | $\hat{\beta}_j$ 有偏，CI 以偏掉的值為中心 |
| **2. 異質變異數（Heteroskedasticity）** | MLR.5 被破壞 | $\text{se}(\hat{\beta}_j) = \hat{\sigma}/\sqrt{SST_j(1-R_j^2)}$ 不正確，CI 寬度算錯 |
| **3. 誤差項非常態** | MLR.6 被破壞 | $(\hat{\beta}_j - \beta_j)/\text{se}(\hat{\beta}_j) \not\sim t_{n-k-1}$，分位數 $q_{1-\alpha/2}$ 不正確 |

> **直觀說明**  
> CI 有三根支柱：「中心要對（不偏）」、「寬度要準（標準誤正確）」、「形狀要對（$t$ 分配成立）」。任何一根倒了，整座建築就歪掉。

---

### 3.4 檢定統計量反轉（Test Statistic Inversion）：CI 與 $t$ 檢定的對偶關係

信賴區間與假設檢定之間存在優美的**對偶關係（Duality）**：它們是同一枚硬幣的兩面，只是固定的對象不同。

#### 完整推導

考慮雙尾檢定 $H_0: \beta_j = c$ vs $H_1: \beta_j \neq c$。

**固定 $c$，看資料落在哪（接受域觀點）**：

**步驟 1：**「不拒絕 $H_0$」等價於 $t$ 統計量落在接受域內：

$$\hat{\beta}_j \in A(c;\alpha) \quad \iff \quad q_{\alpha/2} \le \frac{\hat{\beta}_j - c}{\text{se}(\hat{\beta}_j)} \le q_{1-\alpha/2}$$

**步驟 2：**利用 $q_{\alpha/2} = -q_{1-\alpha/2}$，三段同乘 $\text{se}(\hat{\beta}_j)$ 再加 $c$：

$$A(c;\alpha) = \left\{(\mathbf{y}, \mathbf{x}): c - q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j) \le \hat{\beta}_j \le c + q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right\}$$

**固定資料 $(\mathbf{y}, \mathbf{x})$，看哪些 $\beta_j$ 值相容（信賴區間觀點）**：

**步驟 3：**「$c$ 與資料相容」等價於同一個不等式成立，但現在換 $\beta_j$ 為未知：

$$c \in \text{CI}(\hat{\beta}_j;\alpha) \quad \iff \quad q_{\alpha/2} \le \frac{\hat{\beta}_j - \beta_j}{\text{se}(\hat{\beta}_j)} \le q_{1-\alpha/2}$$

**步驟 4：**重新排列（三段同乘後移項）：

$$\text{CI}(\mathbf{y}, \mathbf{x};\alpha) = \left\{\beta_j: \hat{\beta}_j - q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j) \le \beta_j \le \hat{\beta}_j + q_{1-\alpha/2} \cdot \text{se}(\hat{\beta}_j)\right\}$$

**核心等價關係**：

$$\boxed{\hat{\beta}_j \in A(c;\alpha) \quad \iff \quad c \in \text{CI}(\hat{\beta}_j;\alpha)}$$

也就是說：**$H_0: \beta_j = c$ 在顯著水準 $\alpha$ 下不被拒絕，當且僅當 $c$ 落在 $\hat{\beta}_j$ 的 $(1-\alpha) \times 100\%$ 信賴區間之內。**

> **直觀說明**  
> 假設檢定問的是：「給定一個假設值 $c$，資料是否與它相容？」信賴區間問的是：「給定資料，哪些值都跟它相容？」答案是完全一樣的一組值！CI 就是把所有「不被拒絕的假設值」集中起來而已。反轉觀點，就像站在鏡子兩邊看同一個物體。

---

### 3.5 統計顯著 vs 實務顯著

統計顯著性（Statistical Significance）與實務顯著性（Practical Significance / Economic Significance）是兩個完全不同的概念：

假設 $\beta \ge 0.05$ 才算有實務重要性：

| 情境 | 點估計 $\hat{\beta}$ | CI 是否包含 0 | 統計顯著？ | 實務顯著？ | 判斷 |
|:---:|:---:|:---:|:---:|:---:|:---|
| CI₁ | 0.08 | 否（CI 整個在 0.05 右側） | ✅ | ✅ | 既顯著又有實務意義 |
| CI₂ | 0.01 | 否 | ✅ | ❌ | 統計顯著但效果太小 |
| CI₃ | 0.02 | 是 | ❌ | ❌ | 不顯著也不重要 |
| CI₄ | 0.08 | 是 | ❌ | 不確定 | 樣本太小無法確認 |
| CI₅ | 0.08 | 否（但 CI 橫跨 0.05） | ✅ | 不確定 | 顯著但效果大小不確定 |

> **直觀說明**  
> 統計顯著只回答「效果是否不等於零？」，但一個微不足道的效果（如工資增加 0.001%）在樣本夠大時也能達到統計顯著。實務顯著問的是「效果是否大到值得關心？」兩者缺一不可：既需要統計證據排除偶然，也需要效果大小足以影響決策。

---

## 4. 單一線性限制檢定（Testing a Single Linear Restriction）

### 4.1 $H_0: \beta_1 = \beta_2$ 的 $t$ 統計量構建

考慮對數工資方程式：

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{educ} + \beta_2 \text{exper} + \beta_3 \text{tenure} + u$$

檢定 $H_0: \beta_1 = \beta_2$（教育的報酬率等於工作經驗的報酬率）vs $H_1: \beta_1 \neq \beta_2$。

等價改寫為 $H_0: \beta_1 - \beta_2 = 0$，$t$ 統計量為：

$$t = \frac{\hat{\beta}_1 - \hat{\beta}_2}{\text{se}(\hat{\beta}_1 - \hat{\beta}_2)}$$

#### $\text{se}(\hat{\beta}_1 - \hat{\beta}_2)$ 需要 Var + Cov 的原因

**步驟 1：**計算 $\hat{\beta}_1 - \hat{\beta}_2$ 的變異數：

$$\widehat{\text{Var}}(\hat{\beta}_1 - \hat{\beta}_2) = \widehat{\text{Var}}(\hat{\beta}_1) + \widehat{\text{Var}}(\hat{\beta}_2) - 2\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)$$

**步驟 2：**這來自變異數運算的基本公式——對任意兩個隨機變數 $A, B$：

$$\text{Var}(A - B) = \text{Var}(A) + \text{Var}(B) - 2\text{Cov}(A, B)$$

**步驟 3：**因此標準誤為：

$$\text{se}(\hat{\beta}_1 - \hat{\beta}_2) = \sqrt{\widehat{\text{Var}}(\hat{\beta}_1) + \widehat{\text{Var}}(\hat{\beta}_2) - 2\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)}$$

> **直觀說明**  
> $\hat{\beta}_1$ 和 $\hat{\beta}_2$ 通常不是獨立的（它們來自同一組資料），所以計算差值的標準誤時不能簡單地把兩個變異數相加。共變異數項 $\text{Cov}(\hat{\beta}_1, \hat{\beta}_2)$ 刻劃了它們一起波動的程度——如果正共變異（同漲同跌），差值的波動反而比較小。大多數統計軟體不會直接輸出 $\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)$，因此直接構建 $t$ 統計量通常不方便，於是有了下面的模型重新參數化方法。

#### 其他線性限制範例

以上方法適用於任何 $H_0: c_1\beta_1 + c_2\beta_2 = r$ 形式的單一線性限制，例如：

- $H_0: \beta_1 + \beta_2 = 1$（常數規模報酬）
- $H_0: \beta_1 = 5\beta_2$
- $H_0: \beta_1 = -\frac{1}{2}\beta_2$

---

### 4.2 模型重新參數化方法（Model Reformulation）

有一種更巧妙的方法可以避免手動計算共變異數：**重新定義參數，使得要檢定的限制變成「某個新參數是否為零」**。

#### 完整推導

**步驟 1：定義新參數**

令 $\theta \equiv \beta_1 - \beta_2$。則原始假設變為：

$$H_0: \theta = 0 \quad \text{vs} \quad H_1: \theta \neq 0$$

**步驟 2：用 $\theta$ 改寫模型**

由 $\theta = \beta_1 - \beta_2$，可得 $\beta_1 = \theta + \beta_2$。將其代入原模型：

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{educ} + \beta_2 \text{exper} + \beta_3 \text{tenure} + u$$

$$= \beta_0 + (\theta + \beta_2)\text{educ} + \beta_2 \text{exper} + \beta_3 \text{tenure} + u$$

**步驟 3：展開並重新分組**

$$= \beta_0 + \theta \cdot \text{educ} + \beta_2 \cdot \text{educ} + \beta_2 \cdot \text{exper} + \beta_3 \cdot \text{tenure} + u$$

$$= \beta_0 + \theta \cdot \text{educ} + \beta_2 \underbrace{(\text{educ} + \text{exper})}_{\text{新自變數}} + \beta_3 \cdot \text{tenure} + u$$

**步驟 4：定義新自變數並估計**

令 $W = \text{educ} + \text{exper}$，重新參數化後的模型為：

$$\log(\text{wage}) = \beta_0 + \theta \cdot \text{educ} + \beta_2 \cdot W + \beta_3 \cdot \text{tenure} + u$$

**步驟 5：直接用 OLS 估計此模型**

估計此模型後，$\hat{\theta}$ 的標準誤 $\text{se}(\hat{\theta})$ 由軟體自動計算。檢定 $H_0: \theta = 0$ 只需看 $\hat{\theta}$ 的 $t$ 統計量：

$$t = \frac{\hat{\theta}}{\text{se}(\hat{\theta})} \sim t_{n-k-1} \quad \text{under } H_0$$

> **直觀說明**  
> 模型重新參數化的精髓在於：**同一個模型，換一套參數來寫，數學上完全等價**（可解釋力相同、$SSR$ 相同、$R^2$ 相同），但要檢定的限制變成了「某個斜率是否為零」——而這正是 OLS 軟體報表裡天天在做的標準檢定！這個巧妙的變數代換把共變異數計算的麻煩全丟給了電腦。

---

## 5. F 檢定（F Tests for Multiple Linear Restrictions）

### 5.1 排除限制（Exclusion Restrictions）

在許多實證場景中，我們想同時檢定多個係數是否全部為零。令 $S$ 為 $\{1, 2, \dots, k\}$ 的一個子集，$q = |S|$ 為限制的個數：

$$H_0: \beta_j = 0, \;\forall j \in S \quad \text{vs} \quad H_1: \text{至少一個 } \beta_j \neq 0$$

此 $H_0$ 構成 $q$ 個**排除限制（Exclusion Restrictions）**。

#### 特殊情形

- $S = \{1, 2\}$，$q = 2$：$H_0: \beta_1 = \beta_2 = 0$。
- $S = \{1, 2, \dots, k\}$，$q = k$：$H_0: \beta_1 = \beta_2 = \cdots = \beta_k = 0$（**整體迴歸顯著性檢定, Overall Significance Test**）。

> **直觀說明**  
> 排除限制問的是：「如果我們把某組變數全部從模型中踢掉，模型的配適度會不會受到『顯著的損害』？」如果答案是否定的（配適度沒有顯著下降），那這組變數就可以安心移除。

---

### 5.2 無限制模型 vs 受限制模型

| | 無限制模型（Unrestricted Model, UR） | 受限制模型（Restricted Model, R） |
|:---|:---|:---|
| **包含變數** | 所有 $k$ 個自變數 | 排除 $S$ 中的變數，僅剩 $k - q$ 個自變數 |
| **模型** | $Y = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k + u$ | $Y = \beta_0 + \sum_{j \notin S} \beta_j X_j + u$ |
| **自由度** | $df_{ur} = n - k - 1$ | $df_r = n - (k - q) - 1 = n - k + q - 1$ |
| **SSR** | $SSR_{ur}$（較小或相等） | $SSR_r$（較大或相等） |
| **差異** | $df_r - df_{ur} = q$ | $SSR_r - SSR_{ur} \ge 0$ |

**為什麼 $SSR_r \ge SSR_{ur}$？**

受限制模型是將無限制模型中的 $q$ 個斜率強制設為 0。在最佳化的角度，受限制的解空間是無限制解空間的子集，因此受限制的最小值必然不小於無限制的最小值。

---

### 5.3 F 統計量公式推導

> **定理（F 統計量）**  
> 在 CLM 假設下：
> $$F = \frac{(SSR_r - SSR_{ur}) / q}{SSR_{ur} / (n - k - 1)} \sim F_{q, \; n-k-1} \quad \text{under } H_0$$

#### 推導直觀

**步驟 1：衡量限制帶來的「損失」**

定義限制帶來的 SSR 增量：

$$\Delta SSR = SSR_r - SSR_{ur} \ge 0$$

如果 $H_0$ 為真（被排除的變數確實無用），那麼把它們移除不應造成 $SSR$ 顯著增加，$\Delta SSR$ 應該很小。

**步驟 2：標準化——每個限制帶來的平均損失**

將 $\Delta SSR$ 除以限制的個數 $q$，得到**每個限制的平均 SSR 增量**：

$$\frac{SSR_r - SSR_{ur}}{q}$$

**步驟 3：標準化——用估計的殘差變異數做基準**

無限制模型的殘差變異數估計為：

$$\hat{\sigma}^2_{ur} = \frac{SSR_{ur}}{n - k - 1}$$

**步驟 4：構造 F 比率**

$$F = \frac{\text{每限制的平均 SSR 增量}}{\text{無限制模型的殘差變異數估計}} = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)}$$

**步驟 5：分配推導**

在 CLM 假設下且 $H_0$ 為真時：

- 分子中的 $\Delta SSR / \sigma^2$ 可以表示為 $q$ 個獨立標準常態之平方和（$\chi^2_q$）。
- 分母中的 $SSR_{ur} / \sigma^2 \sim \chi^2_{n-k-1}$。
- 兩者獨立（因為分別對應正交子空間的投影）。

由 $F$ 分配的定義（兩個獨立 $\chi^2$ 各除以自由度的比值）：

$$F = \frac{\chi^2_q / q}{\chi^2_{n-k-1}/(n-k-1)} \sim F_{q, \; n-k-1}$$

**拒絕規則**：

$$\text{拒絕 } H_0 \text{ 當 } F > F_{1-\alpha}(q, \; n-k-1)$$

其中 $F_{1-\alpha}(q, n-k-1)$ 是 $F_{q, n-k-1}$ 分配的 $1-\alpha$ 分位數。注意 $F$ 檢定**只有右尾拒絕**，因為 $\Delta SSR \ge 0$ 使得 $F \ge 0$，且 $H_1$ 預期 $F$ 偏大。

> **直觀說明**  
> F 統計量的邏輯很清楚：「你因為限制而多出的殘差，跟原本就該有的殘差相比，大得離譜嗎？」如果限制帶來的損失相對於背景雜訊來說微不足道（$F$ 很小），就沒理由拒絕 $H_0$；如果損失大到不像是巧合能解釋的（$F$ 很大），就該拒絕。

---

### 5.4 範例：MLB 球員薪資迴歸

#### 無限制模型

$$\widehat{\log(\text{salary})} = \underset{(0.29)}{11.19} + \underset{(0.0121)}{0.0689}\text{years} + \underset{(0.0026)}{0.0126}\text{gamesyr} + \underset{(0.00113)}{0.00098}\text{bavg} + \underset{(0.0161)}{0.0144}\text{hrunsyr} + \underset{(0.0072)}{0.0108}\text{rbisyr}$$

$$n = 353, \quad SSR_{ur} = 183.186, \quad R^2 = 0.6278$$

#### 受限制模型（$H_0: \beta_3 = \beta_4 = \beta_5 = 0$）

$$\widehat{\log(\text{salary})} = \underset{(0.11)}{11.22} + \underset{(0.0125)}{0.0713}\text{years} + \underset{(0.0013)}{0.0202}\text{gamesyr}$$

$$n = 353, \quad SSR_r = 198.311, \quad R^2 = 0.5971$$

#### 計算 F 統計量

**步驟 1：代入數值**

$$F = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)} = \frac{(198.311 - 183.186)/3}{183.186/(353 - 5 - 1)}$$

**步驟 2：計算分子**

$$\frac{198.311 - 183.186}{3} = \frac{15.125}{3} = 5.0417$$

**步驟 3：計算分母**

$$\frac{183.186}{347} = 0.5280$$

**步驟 4：求比值**

$$F = \frac{5.0417}{0.5280} \approx 9.55$$

#### 查表與結論

- 臨界值 $F_{0.95}(3, 347) = 2.63$（由 R 指令 `qf(0.95, 3, 347)` 計算）。
- $9.55 > 2.63$，故在 $\alpha = 5\%$ 下**拒絕** $H_0$。
- **結論**：bavg、hrunsyr 與 rbisyr **聯合顯著**地影響薪資。

#### 有趣的矛盾

注意三個被檢定的變數（bavg、hrunsyr、rbisyr）的**個別 $t$ 統計量都不顯著**（標準誤相對於係數太大）！但 $F$ 檢定卻拒絕了它們聯合為零的假設。這是因為三個變數之間存在高度共線性，$t$ 檢定無法分辨每個變數的獨立貢獻，但 $F$ 檢定可以偵測到它們**整體**的貢獻。

> **直觀說明**  
> 就像三位廚師分別做菜時你分不出誰做的好吃（個別 $t$ 不顯著），但如果把他們三個同時請走，整道宴席的品質明顯下降（$F$ 顯著），你就知道他們整組是有貢獻的。

---

### 5.5 F 與 $t$ 的關係：$t^2_{n-k-1} = F_{1, n-k-1}$

> **命題**：當限制個數 $q = 1$ 時，$F$ 統計量恰等於 $t$ 統計量的平方。

#### 證明

考慮 $H_0: \beta_j = c$ vs $H_1: \beta_j \neq c$（$q = 1$，單一限制）。

**步驟 1：**$t$ 統計量為：

$$t = \frac{\hat{\beta}_j - c}{\text{se}(\hat{\beta}_j)}$$

**步驟 2：**$F$ 統計量（$q = 1$）可以寫為：

$$F = \frac{(SSR_r - SSR_{ur})/1}{SSR_{ur}/(n-k-1)}$$

**步驟 3：**可以證明（通過代數操作，將受限制 OLS 與無限制 OLS 的 SSR 差展開），當 $q = 1$ 時：

$$F = \left(\frac{\hat{\beta}_j - c}{\text{se}(\hat{\beta}_j)}\right)^2 = t^2$$

**步驟 4：**由 $t$ 分配的定義性質，若 $T \sim t_\nu$，則 $T^2 \sim F_{1, \nu}$。因此：

$$t^2_{n-k-1} = F_{1, n-k-1}$$

**步驟 5：**兩者的拒絕規則等價：

$$|t| > q_{1-\alpha/2} \quad \iff \quad t^2 > q_{1-\alpha/2}^2 \quad \iff \quad F > F_{1-\alpha}(1, n-k-1)$$

其中 $q_{1-\alpha/2}^2 = F_{1-\alpha}(1, n-k-1)$（$t$ 分位數的平方等於對應 $F$ 分位數）。

> **直觀說明**  
> 當只檢定一個限制時，$F$ 和 $t$ 完全一致——$F$ 只是 $t$ 的平方而已。但要注意：$t$ 檢定可以做**單尾**（區分正負方向），而 $F$ 檢定只有**雙尾**（平方後失去正負資訊）。因此對單一係數，$t$ 檢定更靈活。

---

### 5.6 F 適合聯合檢定 vs t 適合單一係數

| 檢定工具 | 適用場景 | 限制個數 | 可否單尾 |
|:---|:---|:---:|:---:|
| $t$ 檢定 | 單一係數 $H_0: \beta_j = c$ | $q = 1$ | ✅ |
| $F$ 檢定 | 多個係數聯合 $H_0: \beta_j = 0, \forall j \in S$ | $q \ge 1$ | ❌（僅右尾） |

#### 為什麼不能用多次 $t$ 檢定代替 $F$ 檢定？

**可能發生的矛盾**：

- 情形 A：$t$ 檢定拒絕 $H_0: \beta_1 = 0$，但 $F$ 檢定無法拒絕 $H_0: \beta_1 = \beta_2 = \beta_3 = 0$。
- 情形 B：每個 $t$ 都不顯著，但 $F$ 顯著拒絕。

**根本原因**：多次 $t$ 檢定會導致**多重比較問題（Multiple Comparisons Problem）**，總體型一錯誤率膨脹。$F$ 檢定以正確的方式將所有限制同時納入考量。

**重要警告**：

- $F$ 檢定**不適合**用來判斷單一係數是否顯著。
- 從 $F$ 檢定拒絕 $H_0: \beta_1 = \beta_2 = \beta_3 = 0$，只能說「至少一個不為零」，不能斷言哪一個不為零。

> **直觀說明**  
> 用 $t$ 檢定一個一個查崗，就像分頭搜查——每次查一間房間，每次都有 5% 的機率誤報警報。搜查三間房間，至少誤報一次的總機率遠超 5%！$F$ 檢定則是同時搜查所有房間，把整體誤報率精確控制在 $\alpha$。

---

### 5.7 一般線性限制（非零限制）的 F 檢定

有時理論蘊含的限制不只是「排除某些變數」，而是更複雜的形式：

$$H_0: \beta_1 = 1, \; \beta_2 = 0, \; \beta_3 = 0, \; \beta_4 = 0$$

其中 $\beta_1 = 1$ 是**非零限制**（Non-zero Restriction），$\beta_2 = \beta_3 = \beta_4 = 0$ 是 3 個**排除限制**。

#### 範例

$$\text{Unrestricted Model (1):} \quad Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \beta_3 X_3 + \beta_4 X_4 + u$$

在 $H_0$ 下（代入 $\beta_1 = 1, \beta_2 = \beta_3 = \beta_4 = 0$）：

$$\text{Restricted Model (2):} \quad Y - X_1 = \beta_0 + u$$

#### 計算步驟

**步驟 1：**估計無限制模型 (1)，得 $SSR_{ur}$。

**步驟 2：**計算新應變數 $Y^* = Y - X_1$，估計受限制模型 $Y^* = \beta_0 + u$（即只有截距的模型），得 $SSR_r$。

**步驟 3：**代入 $F$ 統計量公式：

$$F = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)}$$

其中 $q = 4$（4 個限制）。

> **直觀說明**  
> 一般線性限制的 $F$ 檢定與排除限制的 $F$ 檢定程序完全相同，只是受限制模型的設定不同。關鍵在於：先把非零限制「代入」模型得到受限制模型，再照樣計算 $SSR_r$ 與 $SSR_{ur}$ 的差。

---

## 6. 迴歸結果報告（Reporting Regression Results）

### 6.1 報告標準

在學術論文與實證報告中，完整的迴歸結果應包含：

1. **OLS 係數估計值**（$\hat{\beta}_j$）——永遠是核心。
2. **標準誤**（$\text{se}(\hat{\beta}_j)$）或 **$t$ 統計量**（$t_{\hat{\beta}_j}$）——通常報告標準誤（放在括號中），因為從標準誤可以推算任何 $H_0$ 下的 $t$ 值，但反之不然。
3. **信賴區間**——直觀呈現估計的不確定性範圍。
4. **$R^2$ 或調整 $\bar{R}^2$**——整體模型配適度。
5. **樣本大小** $n$。
6. **被解釋變數名稱**。

### 6.2 迴歸方程式報告格式

以 CEO 薪酬模型為例，行內呈現格式：

$$\widehat{\log(\text{salary})} = \underset{(0.042)}{10.523} - \underset{(0.200)}{0.825}\;\text{benefits/salary}$$

$$n = 408, \quad R^2 = 0.040$$

括號內為標準誤。

### 6.3 迴歸表格示範

以教師薪資-退休金替代效果為例，**多欄迴歸表格**可系統展示逐步加入控制變數的結果：

| | Dependent Variable: $\log(\text{salary})$ | | |
|:---|:---:|:---:|:---:|
| **Independent Variables** | **(1)** | **(2)** | **(3)** |
| benefits/salary | $-0.825$ | $-0.605$ | $-0.589$ |
| | $(0.200)$ | $(0.165)$ | $(0.165)$ |
| $\log(\text{enroll})$ | — | $0.0874$ | $0.0881$ |
| | | $(0.0073)$ | $(0.0073)$ |
| $\log(\text{staff})$ | — | $-0.222$ | $-0.218$ |
| | | $(0.050)$ | $(0.050)$ |
| droprate | — | — | $-0.00028$ |
| | | | $(0.00161)$ |
| gradrate | — | — | $0.00097$ |
| | | | $(0.00066)$ |
| Constant | $10.523$ | $10.884$ | $10.738$ |
| | $(0.042)$ | $(0.252)$ | $(0.258)$ |
| Sample size | 408 | 408 | 408 |
| $R^2$ | 0.040 | 0.353 | 0.361 |

*Notes: Standard errors in parentheses.*

#### 表格報告注意事項

- **不要直接複製貼上 R/Stata 的原始輸出**，必須整理成格式化表格。
- 每一欄代表一個模型規格，讀者可比較加入控制變數前後的變化。
- 標準誤一律放在係數正下方的括號中。
- 破折號「—」表示該變數未被納入該規格。

> **直觀說明**  
> 迴歸表格是讓讀者「一目了然」的核心溝通工具。好的表格讓你在三秒內看到：（1）核心變數的效果有多大、（2）加入控制變數後效果穩不穩定、（3）每個估計值有多精確（標準誤越小越精確）。

---

## 7. 總結核心架構圖

```
                    ┌───────────────────────────────────────┐
                    │  CLM 假設：MLR.1 ~ MLR.6（+常態性）    │
                    │  u | X ~ N(0, σ²)                      │
                    └────────────────────┬──────────────────┘
                                         │
                    ┌────────────────────┴──────────────────┐
                    ▼                                       ▼
         ┌────────────────────┐                 ┌────────────────────┐
         │ Theorem 4.1        │                 │ Theorem 4.2        │
         │ β̂ | X ~ N(β, Var)  │                 │ (β̂-β)/se ~ t_{n-k-1}│
         │（有限樣本常態）     │                 │（標準化 → t 分配）  │
         └─────────┬──────────┘                 └────────┬───────────┘
                   │                                     │
        ┌──────────┴──────────┐             ┌────────────┴────────────┐
        ▼                     ▼             ▼                         ▼
 ┌─────────────┐    ┌─────────────┐  ┌─────────────┐         ┌─────────────┐
 │ 信賴區間 CI │    │ t 檢定      │  │ F 檢定      │         │ 單一線性    │
 │ β̂ ± q·se   │    │(單一係數)   │  │(多重限制)   │         │ 限制檢定    │
 └──────┬──────┘    └──────┬──────┘  └──────┬──────┘         └──────┬──────┘
        │                  │                │                       │
        │    ┌─────────────┘                │                       │
        ▼    ▼                              ▼                       ▼
 ┌────────────────┐                 ┌────────────────┐    ┌────────────────┐
 │ 對偶關係       │                 │ SSR_r - SSR_ur │    │ 模型重新       │
 │ β̂∈A(c) ⟺ c∈CI │                 │ / q ÷ SSR_ur   │    │ 參數化         │
 └────────────────┘                 │ /(n-k-1) ~ F   │    │ θ = β₁ - β₂   │
                                    └───────┬────────┘    └────────────────┘
                                            │
                              ┌─────────────┴─────────────┐
                              ▼                           ▼
                      ┌──────────────┐           ┌──────────────┐
                      │ q=1 時       │           │ q>1 時       │
                      │ F = t²       │           │ F 聯合檢定   │
                      │ 等價於雙尾 t │           │ 非 t 可替代  │
                      └──────────────┘           └──────────────┘
```

### 與 Unit 4、Unit 5 的知識橋接

```
Unit 4 (SLR 估計)              Unit 5 (MLR 估計)              Unit 6 (MLR 推論)
───────────────              ───────────────              ───────────────
SLR.1–SLR.5                 MLR.1–MLR.5                   + MLR.6（常態性）
     │                           │                              │
  不偏性                       不偏性 (Thm 3.1)             有限樣本常態 (Thm 4.1)
  Var(β̂)                      Var(β̂) (Thm 3.2)              t 分配 (Thm 4.2)
  BLUE (G-M)                  BLUE (Thm 3.4)                    │
                               OVB 公式                    ┌────┴────┐
                               VIF                         t 檢定   F 檢定
                                                           CI       p 值
                                                           統計 vs 實務顯著
```

| 章節承接 | 從 Unit 5 帶來的基礎 | Unit 6 的新發展 |
|:---|:---|:---|
| 假設體系 | MLR.1–5（Gauss-Markov 假設） | 加入 MLR.6 → CLM 完整假設 |
| 估計量性質 | 不偏性、BLUE | 有限樣本精確分配（常態、$t$、$F$） |
| 標準誤 | $\text{se}(\hat{\beta}_j) = \hat{\sigma}/\sqrt{SST_j(1-R_j^2)}$ | 用標準誤構建 $t$ 統計量、CI、$F$ 統計量 |
| OVB 公式 | $\text{Bias} = \beta_2 \delta_1$ | CI 失效條件之一（OVB 導致 CI 失效） |
| VIF | $VIF_j = 1/(1-R_j^2)$ | 高 VIF → 大標準誤 → $t$ 不顯著但 $F$ 可能顯著 |
