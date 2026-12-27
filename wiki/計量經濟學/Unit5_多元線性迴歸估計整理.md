---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit5
aliases:
  - 多元迴歸
  - MLR
  - OVB
  - Gauss-Markov
up: "[[計量經濟學索引]]"
related: "[[Unit4_簡單線性迴歸整理]]"
---

# Unit 5：多元線性迴歸分析——估計（MLR）概念整理

> **來源**：Introductory Econometrics I — Unit 5: Multiple Regression Analysis—Estimation  
> Instructor: Jen-Che Liao｜National Chengchi University｜Oct 15, 2026  
> 參考教材：Wooldridge Chapter 3

---

## 目錄

1. [MLR 模型介紹](#1-mlr-模型介紹)
2. [MLR 的一階條件與代數性質](#2-mlr-的一階條件與代數性質)
3. [偏效果解讀（Partial Effect / Ceteris Paribus）](#3-偏效果解讀partial-effect--ceteris-paribus)
4. [Partialling-Out 解讀與 Frisch-Waugh-Lovell 定理](#4-partialling-out-解讀與-frisch-waugh-lovell-定理)
5. [配適度 R² 與調整 R̄²](#5-配適度-r2-與調整-r2)
6. [MLR 假設 MLR.1–MLR.5](#6-mlr-假設-mlr1mlr5)
7. [β̂ₗ 的不偏性（Theorem 3.1）](#7-β̂ₗ-的不偏性theorem-31)
8. [遺漏變數偏誤（OVB）⭐ 本章核心](#8-遺漏變數偏誤ovb-本章核心)
9. [包含無關變數](#9-包含無關變數)
10. [OLS 估計量的變異數（Theorem 3.2）與 VIF](#10-ols-估計量的變異數theorem-32與-vif)
11. [估計 σ² 與標準誤](#11-估計-σ2-與標準誤)
12. [控制 vs 不控制 X₂ 的總結](#12-控制-vs-不控制-x2-的總結)
13. [Good Controls vs Bad Controls](#13-good-controls-vs-bad-controls)
14. [Gauss-Markov 定理（Theorem 3.4）](#14-gauss-markov-定理theorem-34)

---

## 1. MLR 模型介紹

### 母體迴歸模型定義

在簡單線性迴歸（SLR）中，我們僅用單一解釋變數來預測應變數，然而在真實經濟社會現象中，一個經濟變數往往受到多重因素共同驅動。若強行只放一個變數，其餘重要因素將被迫擠入未觀察的誤差項 $u$，極易導致內生性問題。

**多元線性迴歸模型（Multiple Linear Regression, MLR）** 包含 $k$ 個自變數（解釋變數），對樣本中第 $i$ 個觀測值（$i = 1, \dots, n$），其母體模型設定為：

$$Y_i = \beta_0 + \beta_1 X_{i1} + \beta_2 X_{i2} + \cdots + \beta_k X_{ik} + u_i$$

其中：
- $Y_i$：第 $i$ 筆觀測值的**應變數**（Dependent Variable / Explained Variable）。
- $X_{i1}, X_{i2}, \dots, X_{ik}$：第 $i$ 筆觀測值的 $k$ 個**自變數**（Independent Variables / Regressors / Covariates）。
- $\beta_0$：**截距項**（Intercept），表示當所有自變數皆為 0 時 $Y$ 的期望基準水準。
- $\beta_1, \beta_2, \dots, \beta_k$：各解釋變數的**斜率母數**（Slope Parameters / Partial Effect Coefficients）。
- $u_i$：**誤差項**（Error Term / Disturbance），包含所有未被納入模型但影響 $Y_i$ 的其他不可觀察因素。

### 向量與矩陣緊湊表示法

我們定義第 $i$ 筆觀測值的自變數行向量 $\mathbf{X}_i$ 與母數行向量 $\boldsymbol{\beta}$（維度皆為 $(k+1) \times 1$）：

$$\mathbf{X}_i = \begin{pmatrix} 1 \\ X_{i1} \\ X_{i2} \\ \vdots \\ X_{ik} \end{pmatrix}, \qquad \boldsymbol{\beta} = \begin{pmatrix} \beta_0 \\ \beta_1 \\ \beta_2 \\ \vdots \\ \beta_k \end{pmatrix}$$

模型可簡潔表為內積形式：

$$Y_i = \mathbf{X}_i' \boldsymbol{\beta} + u_i$$

若將全部 $n$ 筆資料堆疊，可得整體矩陣形式：$\mathbf{Y} = \mathbf{X}\boldsymbol{\beta} + \mathbf{u}$，其中 $\mathbf{X}$ 為 $n \times (k+1)$ 資料矩陣。

### SLR 與 MLR 對照表

| 比較項目 | 簡單線性迴歸（SLR） | 多元線性迴歸（MLR） |
|:---|:---|:---|
| **解釋變數個數** | $1$ 個（$X_1$） | $k$ 個（$X_1, X_2, \dots, X_k$） |
| **母數個數** | $2$ 個（$\beta_0, \beta_1$） | $k+1$ 個（$\beta_0, \beta_1, \dots, \beta_k$） |
| **幾何形狀** | 2 度空間中的一條**直線** | $(k+1)$ 度空間中的一個**超平面（Hyperplane）** |
| **偏誤控制力** | 極弱（其餘影響全推入誤差項 $u$） | 強（可將潛在干擾因子作為控制變數顯式納入） |
| **係數詮釋** | 總效果（包含其他聯動變數之間接效果） | 偏效果（保持其餘納入變數不變下的淨效果） |

### 最小平方法（OLS）估計準則

與 SLR 相同，普通最小平方法（Ordinary Least Squares, OLS）的目標是尋找一組估計值 $(\hat{\beta}_0, \hat{\beta}_1, \dots, \hat{\beta}_k)$，使殘差平方和（Sum of Squared Errors / Sum of Squared Residuals, SSE 或 SSR）最小化：

$$\min_{b_0, b_1, \dots, b_k} SSE(b_0, b_1, \dots, b_k) = \sum_{i=1}^n \left( Y_i - b_0 - b_1 X_{i1} - b_2 X_{i2} - \cdots - b_k X_{ik} \right)^2$$

> **直觀說明**  
> 在 SLR 中，OLS 是在二維平面上畫出一條「讓所有資料點到這條線的垂直距離平方和最小」的最佳配適直線；在 MLR 中，則是將視野提升到高維幾何空間，找尋一個**最佳配適超平面**。「從用一條線解釋，升級到用一個超平面解釋」，讓我們能夠同時從多個維度捕捉真實世界的複雜運作。

---

## 2. MLR 的一階條件與代數性質

### 一階條件（First-Order Conditions, FOC）

要使多元迴歸的殘差平方和 $SSE(b_0, b_1, \dots, b_k)$ 最小化，必須對各個未知係數分別求偏微分並令其為零。令配適殘差為 $\hat{u}_i = Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}$，可得 $k+1$ 個相互聯立的一階條件：

1. **對截距項 $b_0$ 偏微分**：
   $$\frac{\partial SSE}{\partial b_0} = -2 \sum_{i=1}^n \left( Y_i - b_0 - b_1 X_{i1} - \cdots - b_k X_{ik} \right) = 0 \implies \sum_{i=1}^n \hat{u}_i = 0$$

2. **對各斜率項 $b_j$ 偏微分（$j = 1, 2, \dots, k$）**：
   $$\frac{\partial SSE}{\partial b_j} = -2 \sum_{i=1}^n X_{ij} \left( Y_i - b_0 - b_1 X_{i1} - \cdots - b_k X_{ik} \right) = 0 \implies \sum_{i=1}^n X_{ij} \hat{u}_i = 0, \quad \forall j = 1, \dots, k$$

展開成聯立方程式系統如下：

$$\begin{cases}
\displaystyle \sum_{i=1}^n (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}) = 0 \\[10pt]
\displaystyle \sum_{i=1}^n X_{i1} (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}) = 0 \\[10pt]
\displaystyle \sum_{i=1}^n X_{i2} (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}) = 0 \\
\quad \vdots \\
\displaystyle \sum_{i=1}^n X_{ik} (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}) = 0
\end{cases}$$

這是一個由 $k+1$ 個方程式組成的線性聯立方程組，只要自變數之間不存在完全多元共線性（滿足 MLR.3），就能唯一解出 $k+1$ 個 OLS 估計值 $(\hat{\beta}_0, \hat{\beta}_1, \dots, \hat{\beta}_k)$。

### OLS 估計量的 5 條重要代數性質

只要模型包含截距項，OLS 估計值便「完全依據一階條件之純代數運算」必然滿足以下 5 條代數性質（無論母體假設是否成立）：

| 代數性質                  | 數學表示式                                                                                                | 幾何與統計意涵                                                             |
| :-------------------- | :--------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------ |
| **性質 1：殘差總和為 0**      | $\displaystyle \sum_{i=1}^n \hat{u}_i = 0 \iff \bar{\hat{u}} = 0$                                    | 配適超平面上下兩側的垂直殘差互相抵銷，殘差的樣本平均值嚴格為 0。                                   |
| **性質 2：殘差與每個自變數正交**   | $\displaystyle \sum_{i=1}^n X_{ij} \hat{u}_i = 0, \quad \forall j=1,\dots,k$                         | 殘差向量與每個解釋變數在樣本中零相關：$\text{Cov}_{\text{sample}}(X_j, \hat{u}) = 0$。  |
| **性質 3：應變數平均等於配適值平均** | $\displaystyle \sum_{i=1}^n Y_i = \sum_{i=1}^n \hat{Y}_i \iff \bar{Y} = \bar{\hat{Y}}$               | 模型的預測值平均完全等於實際觀測值的平均值。                                              |
| **性質 4：殘差與配適值正交**     | $\displaystyle \sum_{i=1}^n \hat{Y}_i \hat{u}_i = 0$                                                 | 預測值與殘差正交，表示資訊已被完全榨乾，殘差中不再包含任何可預測成分。                                 |
| **性質 5：超平面必過樣本平均點**   | $\displaystyle \bar{Y} = \hat{\beta}_0 + \hat{\beta}_1 \bar{X}_1 + \cdots + \hat{\beta}_k \bar{X}_k$ | 估計出的迴歸超平面保證精確穿過多維空間中的重心中點 $(\bar{X}_1, \dots, \bar{X}_k, \bar{Y})$。 |

### 代數性質推導與證明

- **證明性質 3**：
  由 $Y_i = \hat{Y}_i + \hat{u}_i$，對兩邊取加總：$\sum Y_i = \sum \hat{Y}_i + \sum \hat{u}_i$。代入性質 1（$\sum \hat{u}_i = 0$），即得 $\sum Y_i = \sum \hat{Y}_i$。兩邊除以 $n$ 即得 $\bar{Y} = \bar{\hat{Y}}$。
- **證明性質 4**：
  由於 $\hat{Y}_i = \hat{\beta}_0 + \sum_{j=1}^k \hat{\beta}_j X_{ij}$，因此：
  $$\sum_{i=1}^n \hat{Y}_i \hat{u}_i = \sum_{i=1}^n \left( \hat{\beta}_0 + \sum_{j=1}^k \hat{\beta}_j X_{ij} \right) \hat{u}_i = \hat{\beta}_0 \sum_{i=1}^n \hat{u}_i + \sum_{j=1}^k \hat{\beta}_j \left( \sum_{i=1}^n X_{ij} \hat{u}_i \right)$$
  根據性質 1 和性質 2，$\sum \hat{u}_i = 0$ 且對所有 $j$ 均有 $\sum X_{ij}\hat{u}_i = 0$，故右式每一項皆為 0，得證 $\sum \hat{Y}_i \hat{u}_i = 0$。
- **證明性質 5**：
  由性質 1 的一階條件：$\sum_{i=1}^n (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \cdots - \hat{\beta}_k X_{ik}) = 0$。
  兩邊同除以樣本數 $n$：
  $$\frac{1}{n}\sum_{i=1}^n Y_i - \hat{\beta}_0 - \hat{\beta}_1 \left(\frac{1}{n}\sum_{i=1}^n X_{i1}\right) - \cdots - \hat{\beta}_k \left(\frac{1}{n}\sum_{i=1}^n X_{ik}\right) = 0$$
  整理即得 $\bar{Y} = \hat{\beta}_0 + \hat{\beta}_1 \bar{X}_1 + \cdots + \hat{\beta}_k \bar{X}_k$。

> **直觀說明**  
> 這五條代數性質完全是「數學最佳化一階微分等於零」帶來的機械產物，它並不需要任何經濟學或統計學假設。例如「殘差與解釋變數零相關」，並不代表現實世界中解釋變數與未觀察因素真的獨立，而純粹只是因為 OLS 演算法把所有與 $X$ 線性相關的成分「強行吸收到係數」裡，剩下的殘差自然就與 $X$ 正交了。

---

## 3. 偏效果解讀（Partial Effect / Ceteris Paribus）

### 偏效果（Partial Effect / Ceteris Paribus）數學定義

在 MLR 配適模型中：

$$\hat{Y}_i = \hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \hat{\beta}_2 X_{i2} + \cdots + \hat{\beta}_k X_{ik}$$

當我們讓其中一個解釋變數（例如 $X_1$）變動 $\Delta X_1$，整體預測值的變動量為：

$$\Delta \hat{Y} = \hat{\beta}_1 \Delta X_1 + \hat{\beta}_2 \Delta X_2 + \cdots + \hat{\beta}_k \Delta X_k$$

如果我們保持**其他所有自變數固定不變**（即 $\Delta X_2 = \Delta X_3 = \cdots = \Delta X_k = 0$），則變動關係簡化為：

$$\Delta \hat{Y} = \hat{\beta}_1 \Delta X_1 \iff \frac{\Delta \hat{Y}}{\Delta X_1} = \hat{\beta}_1$$

這就是計量經濟學最核心的概念：**其他條件不變下的偏效果（Ceteris Paribus Effect）**。

### 觀察資料模擬控制實驗

在自然科學實驗中，研究者可以在實驗室內控制溫度、壓力等變數保持不變，只單獨改變某一藥劑劑量來觀察反應。然而，經濟學面對的大多是非實驗性（Nonexperimental / Observational）資料，現實中教育年數高的人通常工作經驗較短、年齡也不同，我們無法在現實中強行「凍結」其他變數。

多元迴歸的革命性價值就在於：**透過數學投影技術，在統計分析上「模擬出控制實驗（Controlled Laboratory Setting）」的效果**，讓我們在觀察資料中也能回答「若兩個人工作經驗與年資完全相同，但教育多一年，工資會差多少？」。

### 具體範例：對數工資方程式（Log Wage Equation）

講義中給出實證估計模型如下（括號內為估計標準誤）：

$$\widehat{\log(\text{wage})} = \underset{(0.104)}{0.284} + \underset{(0.007)}{0.092}\,\text{educ} + \underset{(0.022)}{0.0041}\,\text{exper} + \underset{(0.003)}{0.022}\,\text{tenure}$$

#### 係數 $\hat{\beta}_1 = 0.092$ 的精確解讀：
1. **百分比變動詮釋**：因為應變數為對數型態（Log-linear 模型），斜率係數乘以 100 即為百分比變動。在**固定工作經驗（exper）與現職年資（tenure）不變**的條件下，受教育年數（educ）每增加 1 年，預測工資平均提高 $0.092 \times 100\% = 9.2\%$。
2. **平均效果詮釋**：在控制了工作經驗與年資後，教育程度多 1 年的受雇者，其平均工資高出 9.2%。
3. **其他係數解讀**：
   - $\hat{\beta}_2 = 0.0041$：在教育程度與年資相同下，總工作經驗每多 1 年，工資平均僅微幅增加約 $0.41\%$。
   - $\hat{\beta}_3 = 0.022$：在教育與總工作經驗固定下，在當前公司的年資每多 1 年，工資平均增加約 $2.2\%$。

> **直觀說明**  
> 「在其他條件不變下，教育多一年工資增加 9.2%。」這句話的關鍵在於「其他條件不變」。如果我們不做多元迴歸，直接看教育與工資的單純相關，可能會把年齡較輕（經驗較少）或跳槽頻繁（年資較短）的效應混在一起；MLR 就像一把精準的手術刀，把經驗與年資的干擾剃除，只留下純粹屬於教育的報酬率。

---

## 4. Partialling-Out 解讀與 Frisch-Waugh-Lovell 定理

### 輔助迴歸（Auxiliary Regressions）的概念

多元迴歸中的係數 $\hat{\beta}_1$ 究竟是如何「剔除其他變數影響」的？我們可以透過建構兩個**輔助迴歸（Auxiliary Regressions）** 來徹底揭開其代數結構：

1. **第一步（自變數的淨化）**：用其餘自變數 $X_2, \dots, X_k$ 對 $X_1$ 做迴歸，將 $X_1$ 中能被其他變數線性預測的成分分解出來：
   $$X_{i1} = \hat{\alpha}_0 + \hat{\alpha}_2 X_{i2} + \cdots + \hat{\alpha}_k X_{ik} + \hat{r}_{i1} \equiv \hat{X}_{i1} + \hat{r}_{i1}$$
   - $\hat{X}_{i1}$：$X_1$ 與其他控制變數共有的重疊資訊（配適值）。
   - $\hat{r}_{i1}$：$X_1$ 剔除掉 $X_2, \dots, X_k$ 線性影響後的**純淨殘差（Partialled-Out Residual）**。

2. **第二步（應變數的淨化）**：用相同的其餘自變數 $X_2, \dots, X_k$ 對應變數 $Y$ 做迴歸：
   $$Y_i = \hat{\gamma}_0 + \hat{\gamma}_2 X_{i2} + \cdots + \hat{\gamma}_k X_{ik} + \hat{e}_{i1} \equiv \hat{Y}_{i1} + \hat{e}_{i1}$$
   - $\hat{e}_{i1}$：$Y$ 剔除掉 $X_2, \dots, X_k$ 線性影響後的**純淨殘差**。

### 完整推導：$\hat{\beta}_1$ 的 Partialling-Out 運算

我們現在證明：多元迴歸聯合估計出的 $\hat{\beta}_1$，數值上**完全等價於**純淨殘差之間的單變數迴歸斜率！

$$\hat{\beta}_1 = \frac{\sum_{i=1}^n \hat{r}_{i1} Y_i}{\sum_{i=1}^n \hat{r}_{i1}^2} = \frac{\sum_{i=1}^n \hat{r}_{i1} \hat{e}_{i1}}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

#### 步驟 1：從多元迴歸的一階條件出發
多元迴歸中對 $b_1$ 的 FOC 為：
$$\sum_{i=1}^n X_{i1} \left( Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \hat{\beta}_2 X_{i2} - \cdots - \hat{\beta}_k X_{ik} \right) = 0$$

將 $X_{i1} = \hat{X}_{i1} + \hat{r}_{i1}$ 代入：
$$\sum_{i=1}^n (\hat{X}_{i1} + \hat{r}_{i1}) \hat{u}_i = \sum_{i=1}^n \hat{X}_{i1} \hat{u}_i + \sum_{i=1}^n \hat{r}_{i1} \hat{u}_i = 0$$

#### 步驟 2：利用殘差與配適值正交性質消去 $\hat{X}_{i1}$
因為 $\hat{X}_{i1} = \hat{\alpha}_0 + \sum_{j=2}^k \hat{\alpha}_j X_{ij}$ 是常數與變數 $X_2, \dots, X_k$ 的線性組合，而多元迴歸的 FOC 保證了殘差 $\hat{u}_i$ 與常數項及所有自變數皆正交（$\sum \hat{u}_i = 0$ 且 $\sum X_{ij}\hat{u}_i = 0$），因此：
$$\sum_{i=1}^n \hat{X}_{i1} \hat{u}_i = \hat{\alpha}_0 \sum_{i=1}^n \hat{u}_i + \sum_{j=2}^k \hat{\alpha}_j \left( \sum_{i=1}^n X_{ij}\hat{u}_i \right) = 0$$

於是聯立式簡化為：
$$\sum_{i=1}^n \hat{r}_{i1} \hat{u}_i = \sum_{i=1}^n \hat{r}_{i1} \left( Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_{i1} - \hat{\beta}_2 X_{i2} - \cdots - \hat{\beta}_k X_{ik} \right) = 0$$

#### 步驟 3：利用輔助迴歸殘差的代數性質消去其餘項
由輔助迴歸的 OLS 性質，殘差 $\hat{r}_{i1}$ 必然與該輔助迴歸的所有自變數及其常數項正交：
$$\sum_{i=1}^n \hat{r}_{i1} = 0, \qquad \sum_{i=1}^n \hat{r}_{i1} X_{ij} = 0 \quad (\forall j = 2, \dots, k)$$

因此：
$$\sum_{i=1}^n \hat{r}_{i1} \left( \hat{\beta}_0 + \sum_{j=2}^k \hat{\beta}_j X_{ij} \right) = \hat{\beta}_0 \sum_{i=1}^n \hat{r}_{i1} + \sum_{j=2}^k \hat{\beta}_j \left(\sum_{i=1}^n \hat{r}_{i1} X_{ij}\right) = 0$$

式子進一步精簡為：
$$\sum_{i=1}^n \hat{r}_{i1} \left( Y_i - \hat{\beta}_1 X_{i1} \right) = 0 \implies \sum_{i=1}^n \hat{r}_{i1} Y_i = \hat{\beta}_1 \sum_{i=1}^n \hat{r}_{i1} X_{i1}$$

#### 步驟 4：展開 $\sum \hat{r}_{i1} X_{i1}$
再次將 $X_{i1} = \hat{X}_{i1} + \hat{r}_{i1}$ 代入分母項：
$$\sum_{i=1}^n \hat{r}_{i1} X_{i1} = \sum_{i=1}^n \hat{r}_{i1} (\hat{X}_{i1} + \hat{r}_{i1}) = \sum_{i=1}^n \hat{r}_{i1} \hat{X}_{i1} + \sum_{i=1}^n \hat{r}_{i1}^2$$

由輔助迴歸殘差正交於配適值（性質 4），$\sum_{i=1}^n \hat{r}_{i1} \hat{X}_{i1} = 0$，故：
$$\sum_{i=1}^n \hat{r}_{i1} X_{i1} = \sum_{i=1}^n \hat{r}_{i1}^2$$

代回原式即證得第一部分：
$$\hat{\beta}_1 = \frac{\sum_{i=1}^n \hat{r}_{i1} Y_i}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

#### 步驟 5：替換為純淨殘差 $\hat{e}_{i1}$
因為 $Y_i = \hat{Y}_{i1} + \hat{e}_{i1}$，其中 $\hat{Y}_{i1} = \hat{\gamma}_0 + \sum_{j=2}^k \hat{\gamma}_j X_{ij}$。同樣因為 $\hat{r}_{i1}$ 與常數及 $X_2, \dots, X_k$ 正交，我們有 $\sum_{i=1}^n \hat{r}_{i1} \hat{Y}_{i1} = 0$。因此：
$$\sum_{i=1}^n \hat{r}_{i1} Y_i = \sum_{i=1}^n \hat{r}_{i1} (\hat{Y}_{i1} + \hat{e}_{i1}) = \sum_{i=1}^n \hat{r}_{i1} \hat{e}_{i1}$$

證得第二部分：
$$\hat{\beta}_1 = \frac{\sum_{i=1}^n \hat{r}_{i1} \hat{e}_{i1}}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

### Frisch-Waugh-Lovell（FWL）定理演算法

Frisch-Waugh-Lovell（FWL）定理將上述代數過程系統化，指出任何多元迴歸中單一變數 $X_j$ 的斜率估計值與最終殘差，可完全透過以下三步驟演算法等價求得：

```
[原始多元迴歸] Y 對 X₁, X₂, ..., Xₖ 迴歸 ──► 獲得 β̂ⱼ 與 殘差 û
       ▲
       │ 數值嚴格等價（Numerically Identical）
       ▼
[FWL 三步驟演算法]
Step 1: Y 對其餘變數 (X除外) 迴歸 ───────────► 獲得殘差 êⱼ (Y 的淨化)
Step 2: Xⱼ 對其餘變數 (X除外) 迴歸 ──────────► 獲得殘差 r̂ⱼ (Xⱼ 的淨化)
Step 3: 單變數無截距迴歸：êⱼ 對 r̂ⱼ 迴歸 ─────► 斜率即為 β̂ⱼ，殘差即為 û
```

> **直觀說明**  
> 「先把其他因素的影響從 $X_1$ 和 $Y$ 中去除，剩下的純粹關係就是 $\hat{\beta}_1$。」  
> 這就像你想測量一隻小狗穿上衣服後的淨重增加量：你可以先把空籃子與毛毯的重量分別從小狗和秤上扣除，只拿扣除雜訊後的「淨重量」去做對比。多元迴歸並不是黑盒子，它實質上就是在做「分階段淨化」。

---

## 5. 配適度 $R^2$ 與調整 $\bar{R}^2$

### 判定係數 $R^2$ 的定義

在多元線性迴歸中，總變異平方和（SST）、解釋變異平方和（SSE）與殘差平方和（SSR）定義如下：

$$SST = \sum_{i=1}^n (Y_i - \bar{Y})^2, \qquad SSE = \sum_{i=1}^n (\hat{Y}_i - \bar{Y})^2, \qquad SSR = \sum_{i=1}^n \hat{u}_i^2$$

由 OLS 性質 $\sum \hat{Y}_i \hat{u}_i = 0$ 與 $\bar{Y} = \bar{\hat{Y}}$，變異數可精確分解為 $SST = SSE + SSR$。判定係數 $R^2$ 定義為模型所能解釋之變異占總變異的比例：

$$R^2 \equiv 1 - \frac{SSR}{SST} = \frac{SSE}{SST}$$

- 若迴歸模型包含截距項，則 $0 \le R^2 \le 1$。
- 若人為強制排除截距項，性質 1 不再成立，$SST \neq SSE + SSR$，$R^2$ 可能小於 0。

### $R^2$「只增不減」的致命缺陷

$R^2$ 存在一個嚴重的機械性缺陷：**只要在模型中加入任何新的自變數（無論該變數是否與 $Y$ 有真實關聯），$SSR$ 絕不會增加，$R^2$ 絕不會下降！**

**數學原因**：
OLS 的求解本質是在參數空間中最小化殘差平方和：
$$SSR(k+1) = \min_{b_0, \dots, b_k, b_{k+1}} \sum_{i=1}^n (Y_i - b_0 - \sum_{j=1}^k b_j X_{ij} - b_{k+1} X_{i, k+1})^2$$
原本只有 $k$ 個變數的模型，相當於在 $b_{k+1} = 0$ 的約束條件下的極小化解。當我們放寬限制允許 $b_{k+1}$ 自由取值時，新求得的極小值必然小於或等於受約束時的極小值（即 $SSR_{k+1} \le SSR_k$）。

因此，如果盲目以最大化 $R^2$ 作為選擇變數的標準，研究者將會不斷塞入無意義的變數，導致模型過度配適（Overfitting）。

### 完整推導：調整判定係數 $\bar{R}^2$

為了懲罰多加變數所消耗的自由度，計量經濟學引入**調整判定係數（Adjusted R-squared, $\bar{R}^2$）**。它不是用變異總額，而是改用「不偏變異數估計量」來計算比例：

$$\bar{R}^2 \equiv 1 - \frac{SSR / (n - k - 1)}{SST / (n - 1)}$$

其中：
- $n - k - 1$：殘差平方和的自由度（樣本數 $n$ 扣除估計的 $k+1$ 個參數）。
- $n - 1$：總變異平方和的自由度（樣本數 $n$ 扣除計算平均值 $\bar{Y}$ 所用的 1 個自由度）。

#### 從定義式推導出與 $R^2$ 的轉換公式：

$$\bar{R}^2 = 1 - \frac{SSR}{SST} \cdot \frac{n - 1}{n - k - 1}$$

將 $1 - R^2 = \frac{SSR}{SST}$ 代入上式：

$$\bar{R}^2 = 1 - \frac{n - 1}{n - k - 1} (1 - R^2)$$

#### 進一步拆解懲罰項結構：
將 $\frac{n - 1}{n - k - 1}$ 改寫為 $1 + \frac{k}{n - k - 1}$：

$$\bar{R}^2 = 1 - \left( 1 + \frac{k}{n - k - 1} \right) (1 - R^2) = 1 - (1 - R^2) - \frac{k}{n - k - 1}(1 - R^2)$$

$$\bar{R}^2 = R^2 - \frac{k}{n - k - 1}(1 - R^2)$$

### $R^2$ 與 $\bar{R}^2$ 比較

| 特徵 | $R^2$ | $\bar{R}^2$ |
|:---|:---|:---|
| **值域範圍** | $0 \le R^2 \le 1$（含截距） | 可能為負值（當模型配適極差時），且 $\bar{R}^2 \le R^2$ |
| **新增變數時** | **單調遞增（或持平）** | **可能上升也可能下降** |
| **自由度考量** | 完全忽略自由度消耗 | 對每個新增變數施加自由度懲罰成本 |
| **變數納入準則** | 不能用於模型比較 | 加入新變數使 $\bar{R}^2$ 上升 $\iff$ 該變數的 $t$ 檢定絕對值 $|t| > 1$ |

> **直觀說明**  
> 「$R^2$ 像考試不扣分，答越多分越高；$\bar{R}^2$ 像答錯扣分，亂猜反而降低分數。」  
> 當你在迴歸中多放一個變數時，一方面它會幫忙解釋一點點資料變異（讓 $SSR$ 略微下降），但另一方面它會吃掉一個寶貴的統計自由度（讓分母 $n-k-1$ 變小）。如果這個新變數帶來的貢獻抵不過消耗自由度的代價，$\bar{R}^2$ 就會直接調降給你看！

---

## 6. MLR 假設 MLR.1–MLR.5

要讓 OLS 估計量具備良好的統計性質（如不偏性、變異數公式與高斯-馬可夫最優性），母體資料生成過程必須滿足以下五項古典高斯-馬可夫假設（Gauss-Markov Assumptions）：

### MLR.1：參數線性（Linear in Parameters）
母體模型在未知母數 $\beta_0, \beta_1, \dots, \beta_k$ 上呈現線性關係：
$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \cdots + \beta_k X_k + u$$
*注意*：自變數或應變數本身可以是非線性轉換（例如 $\log(Y)$、$X^2$、$X_1 \cdot X_2$），只要參數是以一次方相乘出現即可。

### MLR.2：隨機抽樣（Random Sampling）
我們擁有來自母體的容量為 $n$ 的隨機樣本 $\{(X_{i1}, X_{i2}, \dots, X_{ik}, Y_i) : i = 1, \dots, n\}$，每筆觀測值相互獨立且來自同一個母體分配（i.i.d.）。

### MLR.3：無完全多元共線性（No Perfect Collinearity）
在樣本（以及母體）中：
1. **沒有任何一個自變數是常數**（所有自變數皆有正的變異數：$\text{Var}(X_j) > 0$）。
2. **各個自變數之間不存在嚴格的完全線性關係**（即不存在不全為零的常數 $c_1, \dots, c_k$ 使得 $c_1 X_{i1} + \cdots + c_k X_{ik} = c$ 恆成立）。

#### 什麼情況會違反 MLR.3？
- **虛擬變數陷阱（Dummy Variable Trap）**：若樣本包含男性（Male）與女性（Female）兩個虛擬變數，若在模型中同時放了截距項、Male 與 Female，因為 $\text{Male}_i + \text{Female}_i = 1$，造成自變數與常數項完全線性相依，矩陣無法求逆。
- **單位重複與代數恆等式**：將個人所得以「新台幣」與「千元新台幣」兩個變數同時放入迴歸；或同時放入消費額、儲蓄額與總所得（當所得嚴格等於消費加儲蓄時）。

*澄清*：自變數之間高度相關（不完全共線性，如相關係數 0.85）**並不違反** MLR.3。它不會破壞估計量的不偏性，只會使變異數放大（詳見第 10 節）。

### MLR.4：條件期望值為零（Zero Conditional Mean / 外生性）
給定任何自變數的取值，誤差項的條件期望值皆為零：
$$E[u \mid X_1, X_2, \dots, X_k] = 0$$

這是計量經濟學**最關鍵的外生性假設**。它保證了未觀察因素在平均意義上與所有自變數毫無關聯。  
若 MLR.4 成立，則自然導出：
1. 無條件期望值為零：$E[u] = 0$。
2. 誤差項與任何自變數皆零共變數：$\text{Cov}(X_j, u) = 0, \quad \forall j=1,\dots,k$。

### MLR.5：同質變異數（Homoskedasticity）
給定任何自變數的取值，誤差項的條件變異數皆為常數 $\sigma^2$：
$$\text{Var}(u \mid X_1, X_2, \dots, X_k) = \sigma^2$$
這意味著隨機干擾的離散程度不會隨自變數的數值大小而改變。

---

### SLR 與 MLR 假設對照表

| 假設編號 | SLR 假設 | MLR 假設 | 兩者差異與演進核心 |
|:---|:---|:---|:---|
| **1** | SLR.1：$Y = \beta_0 + \beta_1 X + u$ | MLR.1：$Y = \beta_0 + \sum_{j=1}^k \beta_j X_j + u$ | 從單變數線性推展為多變數線性組合。 |
| **2** | SLR.2：隨機抽樣 $(X_i, Y_i)$ | MLR.2：隨機抽樣 $(\mathbf{X}_i, Y_i)$ | 抽樣單位從成對擴充為多元向量。 |
| **3** | SLR.3：$X$ 具樣本變異（$SST_x > 0$） | MLR.3：**無完全多元共線性** | 不僅個別變數要有變異，且變數間不可完全線性共線。 |
| **4** | SLR.4：$E[u \mid X] = 0$ | MLR.4：$E[u \mid X_1, \dots, X_k] = 0$ | 外生性條件必須對所有納入的自變數同時成立。 |
| **5** | SLR.5：$\text{Var}(u \mid X) = \sigma^2$ | MLR.5：$\text{Var}(u \mid X_1, \dots, X_k) = \sigma^2$ | 同質變異數擴展至多維條件空間。 |

> **直觀說明**  
> 假設 MLR.1 到 MLR.4 是為了保證估計量的**公正性（不偏性）**；而 MLR.5 是為了保證估計量的**精準度（最小變異數與標準誤公式正確性）**。如果 MLR.4 破裂，就像天平砝碼本身被磁鐵吸住，秤出來的估計值系統性歪掉；如果 MLR.5 破裂，天平雖然沒歪（仍不偏），但晃動程度在不同物體下不一樣，標準誤公式需要修正。

---

## 7. $\hat{\beta}_\ell$ 的不偏性（Theorem 3.1）

### 定理陳述（Theorem 3.1: Unbiasedness of OLS）

> **定理 3.1（OLS 估計量的不偏性）**  
> 在假設 **MLR.1 至 MLR.4** 成立下，OLS 估計量為母體真實參數的不偏估計量（Unbiased Estimator）：
> $$E[\hat{\beta}_j] = \beta_j, \quad \forall j = 0, 1, \dots, k$$

### 完整數學推導（以 $\hat{\beta}_1$ 為例）

我們利用第 4 節推導出的 Partialling-Out 公式，給予最嚴謹且漂亮的證明步驟：

#### 步驟 1：使用純淨殘差表示 $\hat{\beta}_1$
由 Partialling-out 公式，$\hat{\beta}_1$ 可寫成：
$$\hat{\beta}_1 = \frac{\sum_{i=1}^n \hat{r}_{i1} Y_i}{\sum_{i=1}^n \hat{r}_{i1}^2}$$
其中 $\hat{r}_{i1}$ 為 $X_{i1}$ 對其餘變數 $X_{i2}, \dots, X_{ik}$ 迴歸的 OLS 殘差。

#### 步驟 2：代入母體真實模型 $Y_i$（由 MLR.1 保證）
將 $Y_i = \beta_0 + \beta_1 X_{i1} + \beta_2 X_{i2} + \cdots + \beta_k X_{ik} + u_i$ 代入分子：
$$\sum_{i=1}^n \hat{r}_{i1} Y_i = \sum_{i=1}^n \hat{r}_{i1} \left( \beta_0 + \beta_1 X_{i1} + \beta_2 X_{i2} + \cdots + \beta_k X_{ik} + u_i \right)$$
拆解各項：
$$\sum_{i=1}^n \hat{r}_{i1} Y_i = \beta_0 \sum_{i=1}^n \hat{r}_{i1} + \beta_1 \sum_{i=1}^n \hat{r}_{i1} X_{i1} + \sum_{j=2}^k \beta_j \left( \sum_{i=1}^n \hat{r}_{i1} X_{ij} \right) + \sum_{i=1}^n \hat{r}_{i1} u_i$$

#### 步驟 3：利用輔助迴歸殘差代數性質化簡
因為 $\hat{r}_{i1}$ 是輔助迴歸的殘差，根據一階條件：
- $\sum_{i=1}^n \hat{r}_{i1} = 0$（殘差和為零）
- $\sum_{i=1}^n \hat{r}_{i1} X_{ij} = 0, \quad \forall j = 2, \dots, k$（殘差與所有控制變數正交）

因此，常數項與第 2 到第 $k$ 個變數項全部消失！分子僅剩下：
$$\sum_{i=1}^n \hat{r}_{i1} Y_i = \beta_1 \sum_{i=1}^n \hat{r}_{i1} X_{i1} + \sum_{i=1}^n \hat{r}_{i1} u_i$$

#### 步驟 4：代入 $X_{i1} = \hat{X}_{i1} + \hat{r}_{i1}$
由於殘差正交於配適值，$\sum \hat{r}_{i1} \hat{X}_{i1} = 0$，故 $\sum \hat{r}_{i1} X_{i1} = \sum \hat{r}_{i1}^2$。因此：
$$\sum_{i=1}^n \hat{r}_{i1} Y_i = \beta_1 \sum_{i=1}^n \hat{r}_{i1}^2 + \sum_{i=1}^n \hat{r}_{i1} u_i$$

將分子代回 $\hat{\beta}_1$：
$$\hat{\beta}_1 = \frac{\beta_1 \sum_{i=1}^n \hat{r}_{i1}^2 + \sum_{i=1}^n \hat{r}_{i1} u_i}{\sum_{i=1}^n \hat{r}_{i1}^2} = \beta_1 + \frac{\sum_{i=1}^n \hat{r}_{i1} u_i}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

#### 步驟 5：取條件期望值（利用 MLR.2 與 MLR.4）
令所有解釋變數的資料矩陣為 $\mathbf{X}$。給定 $\mathbf{X}$ 下，殘差 $\hat{r}_{i1}$ 完全由自變數決定，因此在此條件下被視為**已知的常數**：
$$E[\hat{\beta}_1 \mid \mathbf{X}] = E\left[ \beta_1 + \frac{\sum_{i=1}^n \hat{r}_{i1} u_i}{\sum_{i=1}^n \hat{r}_{i1}^2} \ \Bigg|\ \mathbf{X} \right] = \beta_1 + \frac{\sum_{i=1}^n \hat{r}_{i1} E[u_i \mid \mathbf{X}]}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

根據假設 MLR.2（隨機抽樣，每筆觀測值相互獨立）與 MLR.4（外生性條件），有：
$$E[u_i \mid \mathbf{X}] = E[u_i \mid X_{i1}, X_{i2}, \dots, X_{ik}] = 0$$

因此第二項嚴格為 0：
$$E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1 + 0 = \beta_1$$

#### 步驟 6：由重複期望定律（Law of Iterated Expectations, LIE）得無條件期望值
$$E[\hat{\beta}_1] = E_{\mathbf{X}}\left[ E[\hat{\beta}_1 \mid \mathbf{X}] \right] = E_{\mathbf{X}}[\beta_1] = \beta_1$$
同理可證對所有斜率項 $\hat{\beta}_j$ 及截距項 $\hat{\beta}_0$ 皆成立。證畢！

> **直觀說明**  
> 不偏性的推導精髓在於：$\hat{\beta}_1$ 可以被拆成「母體真值 $\beta_1$」加上「抽樣誤差項的線性加權組合」。只要自變數與誤差項完全無關（MLR.4），在大量重複抽樣下，這些隨機雜訊加總平均後就會徹底歸零，估計量的中心點精準無誤地落在真理之上。

---

## 8. 遺漏變數偏誤（OVB）⭐ 本章核心

### 真實模型 vs. 短迴歸 vs. 長迴歸

在計量實證中最常發生的災難，就是研究者無法取得某些關鍵變數的資料（例如個人的天生能力、企業的文化、家庭背景等），導致迴歸模型遺漏了解釋變數。

假設**母體真實模型**（True Population Model）包含兩個變數，且滿足外生性假定：
$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + u, \qquad E[u \mid X_1, X_2] = 0$$
- $Y$：工資（Wage）
- $X_1$：教育年數（Education）——我們感興趣的核心變數
- $X_2$：天生能力（Ability）——無法被直接觀察的變數

我們對照兩種估計規格：
1. **長迴歸（Long Regression / Correct Specification）**：
   納入了 $X_2$，估計方程式為：
   $$\hat{Y} = \hat{\beta}_0 + \hat{\beta}_1 X_1 + \hat{\beta}_2 X_2$$
   根據定理 3.1，此處的長迴歸估計量 $\hat{\beta}_1$ 是**不偏的**（$E[\hat{\beta}_1] = \beta_1$）。

2. **短迴歸（Short Regression / Underspecified Model）**：
   遺漏了 $X_2$，只對 $X_1$ 做簡單線性迴歸：
   $$\tilde{Y} = \tilde{\beta}_0 + \tilde{\beta}_1 X_1$$
   此處的估計量以波浪號 $\tilde{\beta}_1$ 表示。

### 完整推導：OVB 公式（展開每一步）

我們現在推導短迴歸估計量 $\tilde{\beta}_1$ 與長迴歸不偏估計量 $\hat{\beta}_1$ 之間的代數恆等關係：

#### 步驟 1：寫出短迴歸斜率估計量的標準公式
$$\tilde{\beta}_1 = \frac{\sum_{i=1}^n (X_{i1} - \bar{X}_1) Y_i}{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2}$$

#### 步驟 2：將樣本長迴歸的配適恆等式代入 $Y_i$
由長迴歸的 OLS 配適結果，$Y_i$ 可以嚴格分解為配適值加殘差：
$$Y_i = \hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \hat{\beta}_2 X_{i2} + \hat{u}_i$$
代入短迴歸分子的 $Y_i$：
$$\sum_{i=1}^n (X_{i1} - \bar{X}_1) Y_i = \sum_{i=1}^n (X_{i1} - \bar{X}_1) \left( \hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \hat{\beta}_2 X_{i2} + \hat{u}_i \right)$$

#### 步驟 3：逐項展開分子
$$\begin{aligned}
\sum_{i=1}^n (X_{i1} - \bar{X}_1) Y_i &= \hat{\beta}_0 \sum_{i=1}^n (X_{i1} - \bar{X}_1) \\
&\quad + \hat{\beta}_1 \sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i1} \\
&\quad + \hat{\beta}_2 \sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i2} \\
&\quad + \sum_{i=1}^n (X_{i1} - \bar{X}_1) \hat{u}_i
\end{aligned}$$

#### 步驟 4：化簡每一項
1. 第一項：由離均差總和性質，$\sum (X_{i1} - \bar{X}_1) = 0$，故第一項為 $0$。
2. 第二項：由代數性質 $\sum (X_{i1} - \bar{X}_1) X_{i1} = \sum (X_{i1} - \bar{X}_1)^2$。
3. 第四項：展開為 $\sum X_{i1}\hat{u}_i - \bar{X}_1 \sum \hat{u}_i$。根據**長迴歸的 OLS 一階條件**，$\sum \hat{u}_i = 0$ 且 $\sum X_{i1}\hat{u}_i = 0$，因此第四項**嚴格等於 0**！

分子式簡化為：
$$\sum_{i=1}^n (X_{i1} - \bar{X}_1) Y_i = \hat{\beta}_1 \sum_{i=1}^n (X_{i1} - \bar{X}_1)^2 + \hat{\beta}_2 \sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i2}$$

#### 步驟 5：兩邊同除以 $\sum (X_{i1} - \bar{X}_1)^2$
$$\tilde{\beta}_1 = \hat{\beta}_1 \frac{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2}{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2} + \hat{\beta}_2 \frac{\sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i2}}{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2}$$

定義 $\tilde{\delta}_1$ 為**輔助迴歸（用 $X_1$ 預測遺漏變數 $X_2$）** 的 OLS 斜率估計值：
$$\tilde{\delta}_1 \equiv \frac{\sum_{i=1}^n (X_{i1} - \bar{X}_1) X_{i2}}{\sum_{i=1}^n (X_{i1} - \bar{X}_1)^2}$$

於是我們獲得了無比優美的**樣本代數連結式**：

$$\tilde{\beta}_1 = \hat{\beta}_1 + \hat{\beta}_2 \tilde{\delta}_1$$

#### 步驟 6：取期望值導出 OVB 公式
給定樣本 $\mathbf{X} = (X_1, X_2)$，對兩邊取條件期望值。已知長迴歸不偏 $E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1$ 且 $E[\hat{\beta}_2 \mid \mathbf{X}] = \beta_2$：
$$E[\tilde{\beta}_1 \mid \mathbf{X}] = \beta_1 + \beta_2 \tilde{\delta}_1$$

再對 $\mathbf{X}$ 取無條件期望值，令母體輔助迴歸斜率為 $\delta_1 = \frac{\text{Cov}(X_1, X_2)}{\text{Var}(X_1)}$：

$$E[\tilde{\beta}_1] = \beta_1 + \beta_2 \delta_1$$

由此可得**遺漏變數偏誤（OVB）** 的經典公式：

$$\text{Bias}(\tilde{\beta}_1) \equiv E[\tilde{\beta}_1] - \beta_1 = \beta_2 \delta_1 = \beta_2 \cdot \frac{\text{Cov}(X_1, X_2)}{\text{Var}(X_1)}$$

### OVB 發生的兩大必備條件

根據 $\text{Bias} = \beta_2 \delta_1$，遺漏變數偏誤要發生，必須**同時滿足**以下兩個條件：
1. **$\beta_2 \neq 0$（遺漏變數具解釋力）**：被遺漏的變數 $X_2$ 在母體中真正對應變數 $Y$ 有影響。
2. **$\delta_1 \neq 0$（遺漏變數與自變數相關）**：被遺漏的變數 $X_2$ 與模型中的自變數 $X_1$ 在母體中有線性相關（$\text{Cov}(X_1, X_2) \neq 0$）。

若任一條件不成立，則 $\text{Bias} = 0$，短迴歸估計量依然不偏！
- 若 $\beta_2 = 0$：表示遺漏的是無關緊要的垃圾變數，不造成偏誤。
- 若 $\delta_1 = 0$：表示遺漏變數雖然重要，但與 $X_1$ 完全無關（例如隨機分派實驗中的個人特徵），短迴歸估計量依然不偏。

### OVB 方向判斷表（3×3 表格）

偏誤的方向由 $\beta_2$ 的正負號與 $\text{Corr}(X_1, X_2)$（即 $\delta_1$）的正負號的乘積決定：

| | $\text{Corr}(X_1, X_2) > 0$（正相關） | $\text{Corr}(X_1, X_2) = 0$（無相關） | $\text{Corr}(X_1, X_2) < 0$（負相關） |
|:---|:---:|:---:|:---:|
| **$\beta_2 > 0$（對 Y 有正效果）** | **正向偏誤（Positive Bias）**<br>（向上偏誤 $E[\tilde{\beta}_1] > \beta_1$） | **無偏誤（No Bias）**<br>（$E[\tilde{\beta}_1] = \beta_1$） | **負向偏誤（Negative Bias）**<br>（向下偏誤 $E[\tilde{\beta}_1] < \beta_1$） |
| **$\beta_2 = 0$（對 Y 無效果）** | **無偏誤（No Bias）** | **無偏誤（No Bias）** | **無偏誤（No Bias）** |
| **$\beta_2 < 0$（對 Y 有負效果）** | **負向偏誤（Negative Bias）**<br>（向下偏誤 $E[\tilde{\beta}_1] < \beta_1$） | **無偏誤（No Bias）**<br>（$E[\tilde{\beta}_1] = \beta_1$） | **正向偏誤（Positive Bias）**<br>（向上偏誤 $E[\tilde{\beta}_1] > \beta_1$） |

#### 偏誤術語辨析
- **向上偏誤（Upward Bias / Positive Bias）**：$E[\tilde{\beta}_1] > \beta_1$（估計值平均而言高於真值）。
- **向下偏誤（Downward Bias / Negative Bias）**：$E[\tilde{\beta}_1] < \beta_1$（估計值平均而言低於真值）。
- **趨零偏誤（Bias toward Zero / Attenuation Bias）**：$E[\tilde{\beta}_1]$ 比真值更靠近 0（效果被低估）。

### 經典實證範例：教育投資報酬率與天生能力

考慮工資決定模型：
$$\log(\text{wage}) = \beta_0 + \beta_1\,\text{educ} + \beta_2\,\text{ability} + u$$
- $X_1 = \text{educ}$（教育年數）
- $X_2 = \text{ability}$（天生能力，無法觀察）

**偏誤方向推斷**：
1. 天生能力越高，工作表現越好，工資越高 $\implies \beta_2 > 0$。
2. 天生能力越高的人，通常越容易完成更高年級的學業 $\implies \text{Corr}(\text{educ}, \text{ability}) > 0 \implies \delta_1 > 0$。
3. 偏誤項為 $\beta_2 \delta_1 > 0$（正向偏誤 / 向上偏誤）。

**結論**：若在工資迴歸中遺漏天生能力，短迴歸估計出的教育報酬率 $\tilde{\beta}_1$ 會**嚴重高估**教育的真實因果報酬！因為短迴歸把「高能力原本就會拿高薪」的好處，張冠李戴地全算到了「多讀書」的頭上。

> **直觀說明**  
> 「遺漏了一個同時影響 X 和 Y 的因素，就像秤沒歸零，量出來的重量一定有偏差。」  
> 當你看到公雞叫（$X_1$）和太陽升起（$Y$）高度相關，如果你遺漏了地球自轉（$X_2$），你就會誤以為是公雞把太陽叫起來的！

---

## 9. 包含無關變數

### 過度設定模型（Overspecified Model）

與遺漏變數相對的情況是：母體真實模型其實只需要一個變數：
$$Y = \beta_0 + \beta_1 X_1 + u$$
但研究者在毫無依據的情況下，額外納入了完全不相關的變數 $X_2$（即母體中真實的 $\beta_2 = 0$）：
$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + u$$

### 包含無關變數的後果分析

1. **對不偏性的影響：毫無影響（依然不偏！）**
   因為母體真值 $\beta_2 = 0$，模型依然滿足 MLR.1–MLR.4。根據定理 3.1：
   $$E[\hat{\beta}_1] = \beta_1, \qquad E[\hat{\beta}_2] = \beta_2 = 0$$
   因此，誤加無關變數**不會造成任何估計偏誤**。

2. **對估計精準度（變異數）的影響：有害（增大變異數！）**
   根據即將在下一節介紹的定理 3.2，估計量變異數為：
   $$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{SST_1 (1 - R_1^2)}$$
   - 在原本正確的模型中，因為沒有 $X_2$，分母的 $R_1^2 = 0$，$\text{Var}(\tilde{\beta}_1) = \frac{\sigma^2}{SST_1}$。
   - 在多加了 $X_2$ 的模型中，只要 $X_1$ 與 $X_2$ 在樣本中存在哪怕一點點相關性（$R_1^2 > 0$），分母的 $(1 - R_1^2) < 1$，導致 $\text{Var}(\hat{\beta}_1)$ 變大！
   - 同時，自由度減少了 1，使標準誤的估計更不穩定。

> **直觀說明**  
> 「加了一個沒用的變數，就像背著多餘的行李跑步，雖然方向沒偏，但速度會慢。」  
> 你不會走錯路（仍然不偏），但你背了不必要的負擔，導致你的腳步晃動劇烈（變異數膨脹，估計精度下降）。

---

## 10. OLS 估計量的變異數（Theorem 3.2）與 VIF

### 定理陳述（Theorem 3.2: Sampling Variance of OLS）

> **定理 3.2（OLS 估計量的抽樣變異數）**  
> 在高斯-馬可夫假設 **MLR.1 至 MLR.5** 成立下，條件於所有自變數 $\mathbf{X}$，OLS 斜率估計量 $\hat{\beta}_j$ 的抽樣變異數為：
> $$\text{Var}(\hat{\beta}_j \mid \mathbf{X}) = \frac{\sigma^2}{SST_j (1 - R_j^2)}, \quad \forall j = 1, \dots, k$$
> 其中：
> - $\sigma^2 = \text{Var}(u \mid \mathbf{X})$ 為母體誤差項變異數。
> - $SST_j = \sum_{i=1}^n (X_{ij} - \bar{X}_j)^2$ 為第 $j$ 個自變數的總平方和。
> - $R_j^2$ 為**輔助迴歸**的判定係數（將 $X_j$ 對其餘所有自變數做 OLS 迴歸求得的 $R^2$）。

### 完整數學推導（以 $\hat{\beta}_1$ 為例）

#### 步驟 1：寫出 $\hat{\beta}_1$ 的線性權重表示法
由第 7 節不偏性推導步驟 4：
$$\hat{\beta}_1 = \beta_1 + \frac{\sum_{i=1}^n \hat{r}_{i1} u_i}{\sum_{i=1}^n \hat{r}_{i1}^2} = \beta_1 + \sum_{i=1}^n w_{i1} u_i$$
其中權重定義為 $w_{i1} \equiv \frac{\hat{r}_{i1}}{\sum_{i=1}^n \hat{r}_{i1}^2}$。

#### 步驟 2：條件變異數展開
給定自變數資料矩陣 $\mathbf{X}$，殘差 $\hat{r}_{i1}$ 為常數，故權重 $w_{i1}$ 為常數：
$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \text{Var}\left( \beta_1 + \sum_{i=1}^n w_{i1} u_i \ \Bigg|\ \mathbf{X} \right) = \text{Var}\left( \sum_{i=1}^n w_{i1} u_i \ \Bigg|\ \mathbf{X} \right)$$

根據 MLR.2（隨機抽樣使各觀測值的誤差項條件互不相關，$\text{Cov}(u_i, u_m \mid \mathbf{X}) = 0, \forall i \neq m$）：
$$\text{Var}\left( \sum_{i=1}^n w_{i1} u_i \ \Bigg|\ \mathbf{X} \right) = \sum_{i=1}^n w_{i1}^2 \text{Var}(u_i \mid \mathbf{X})$$

#### 步驟 3：代入 MLR.5（同質變異數假定）
由 MLR.5，對所有觀測值 $\text{Var}(u_i \mid \mathbf{X}) = \sigma^2$：
$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \sigma^2 \sum_{i=1}^n w_{i1}^2$$

#### 步驟 4：代入權重平方和並化簡
$$\sum_{i=1}^n w_{i1}^2 = \sum_{i=1}^n \left( \frac{\hat{r}_{i1}}{\sum_{i=1}^n \hat{r}_{i1}^2} \right)^2 = \frac{\sum_{i=1}^n \hat{r}_{i1}^2}{\left( \sum_{i=1}^n \hat{r}_{i1}^2 \right)^2} = \frac{1}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

因此：
$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{\sum_{i=1}^n \hat{r}_{i1}^2}$$

#### 步驟 5：連結輔助迴歸判定係數 $R_1^2$
在輔助迴歸 $X_1 = \hat{\alpha}_0 + \hat{\alpha}_2 X_2 + \cdots + \hat{\alpha}_k X_k + \hat{r}_1$ 中：
- 應變數 $X_1$ 的總平方和為 $SST_1 = \sum (X_{i1} - \bar{X}_1)^2$。
- 輔助迴歸的殘差平方和為 $SSR_1 = \sum \hat{r}_{i1}^2$。
- 輔助迴歸的判定係數為 $R_1^2 = 1 - \frac{SSR_1}{SST_1} \implies \sum \hat{r}_{i1}^2 = SST_1 (1 - R_1^2)$。

將 $\sum \hat{r}_{i1}^2 = SST_1 (1 - R_1^2)$ 代回，證得：
$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{SST_1 (1 - R_1^2)}$$

### 決定變異數大小的三大要素

$$\text{Var}(\hat{\beta}_j) = \underbrace{\sigma^2}_{\text{要素 1}} \times \underbrace{\frac{1}{SST_j}}_{\text{要素 2}} \times \underbrace{\frac{1}{1 - R_j^2}}_{\text{要素 3}}$$

| 要素 | 符號與名稱 | 影響方向 | 統計與經濟直觀 |
|:---|:---|:---:|:---|
| **要素 1** | $\sigma^2$：誤差項變異數 | $\sigma^2 \uparrow \implies \text{Var} \uparrow$ | 母體不可觀察雜訊越大，資料點散落越開，估計超平面的不確定性自然越高。 |
| **要素 2** | $SST_j$：自變數總變異 | $SST_j \uparrow \implies \text{Var} \downarrow$ | 樣本數 $n$ 越大，或 $X_j$ 本身分佈範圍越廣，提供越多變異資訊，估計越精確。 |
| **要素 3** | $R_j^2$：變數間共線性程度 | $R_j^2 \uparrow \implies \text{Var} \uparrow$ | $X_j$ 與其餘自變數相關度越高，能被他人取代程度越高，留給 $X_j$ 的獨特資訊越少。 |

### 變異數膨脹因子（Variance Inflation Factor, VIF）

定義第 $j$ 個自變數的**變異數膨脹因子（VIF）** 為：

$$VIF_j \equiv \frac{1}{1 - R_j^2} \ge 1$$

則變異數公式可改寫為：
$$\text{Var}(\hat{\beta}_j) = \frac{\sigma^2}{SST_j} \cdot VIF_j$$
- 當 $R_j^2 = 0$（$X_j$ 與其餘自變數完全無關）時，$VIF_j = 1$，變異數達到理論最小值。
- 當 $R_j^2 \to 1$（嚴重複共線性，Multicollinearity）時，$VIF_j \to \infty$，變異數急劇爆炸！
- **實務經驗法則**：當 $VIF_j > 10$（相當於 $R_j^2 > 0.9$）時，實務上通常視為存在嚴重的共線性問題。

> **直觀說明**  
> 「當 $X_1$ 可以被其他 $X$ 很好地預測時，$R_1^2$ 接近 1，VIF 爆炸，估計就不精準了。」  
> 想像兩位籃球球員在場上總是形影不離、動作完全同步（高度共線性）。雖然球隊贏球了，但教練根本分不清楚到底是誰的貢獻；數據分析師估計出來的球員個人戰力值變異數極大，標準誤飆高，導致個別係數的 $t$ 檢定全部不顯著。

---

## 11. 估計 $\sigma^2$ 與標準誤

### 誤差項變異數的不偏估計量（Theorem 3.3）

在真實世界中，母體誤差變異數 $\sigma^2$ 是未知的，必須從樣本殘差 $\hat{u}_i$ 來估計。

> **定理 3.3（$\sigma^2$ 的不偏估計量）**  
> 在高斯-馬可夫假設 **MLR.1 至 MLR.5** 成立下，$\sigma^2$ 的不偏估計量為：
> $$\hat{\sigma}^2 = \frac{1}{n - k - 1} \sum_{i=1}^n \hat{u}_i^2 = \frac{SSR}{n - k - 1}$$
> 滿足 $E[\hat{\sigma}^2] = \sigma^2$。

### 為什麼自由度分母是 $n - k - 1$？

為什麼不是除以 $n$？這涉及殘差所受到的線性約束：
1. 我們有 $n$ 個殘差平方 $\{\hat{u}_1^2, \hat{u}_2^2, \dots, \hat{u}_n^2\}$。
2. 然而，這 $n$ 個殘差並不是自由隨意變動的。根據 OLS 求解的一階條件（FOC），它們受到嚴格的 $k+1$ 個線性方程式拘束：
   $$\sum_{i=1}^n \hat{u}_i = 0 \quad (1 \text{ 個約束})$$
   $$\sum_{i=1}^n X_{ij} \hat{u}_i = 0, \quad j=1,\dots,k \quad (k \text{ 個約束})$$
3. 一旦確定了其中 $n - (k+1)$ 個殘差，剩下的 $k+1$ 個殘差就完全被鎖定無法自由變動。因此，殘差向量的真正**自由維度（Degrees of Freedom, $df$）** 只有 $n - k - 1$。
4. 若除以 $n$，會低估母體誤差變異數；只有除以真正自由的維度 $n - k - 1$，才能達成不偏性。

### 迴歸標準誤（SER）與估計係數標準誤

#### 迴歸標準誤（Standard Error of Regression, SER）
$$\hat{\sigma} = \sqrt{\hat{\sigma}^2} = \sqrt{\frac{SSR}{n - k - 1}}$$
SER 衡量模型預測未被解釋部分之標準差（單位與 $Y$ 相同）。一般而言，當模型納入有解釋力的控制變數時，SER 會顯著下降。

#### 係數標準誤（Standard Error of $\hat{\beta}_j$）
將 $\hat{\sigma}^2$ 代入定理 3.2 的變異數公式並開根號，即得 OLS 估計量在同質變異數下的**標準誤（Standard Error）**：

$$\text{se}(\hat{\beta}_j) = \frac{\hat{\sigma}}{\sqrt{SST_j (1 - R_j^2)}} = \frac{\hat{\sigma}}{\sqrt{SST_j}} \cdot \sqrt{VIF_j}$$

此標準誤是後續進行 $t$ 檢定（$t = \frac{\hat{\beta}_j - \beta_{j,0}}{\text{se}(\hat{\beta}_j)}$）與建構信賴區間的必備基石。

> **直觀說明**  
> 自由度 $n - k - 1$ 就是「你扣除成本後真正賺到的淨資訊量」。你有 $n$ 筆資料，但為了在多維空間定位出超平面，你必須花費 $k+1$ 個參數的代價去綁定超平面，剩下的 $n - k - 1$ 才是真正能用來檢驗隨機波動有多大的獨立資訊。

---

## 12. 控制 vs 不控制 $X_2$ 的總結

在建構實證模型時，我們經常面臨天人交戰：**到底該不該把另一個變數 $X_2$ 放進模型當作控制變數？**

講義 Slide 21 將此問題系統化整理成經典的 $2 \times 2$ 決策矩陣（依據 $X_2$ 是否真正影響 $Y$，以及 $X_2$ 是否與核心變數 $X_1$ 相關）：

### $2 \times 2$ 決策總結表格

| 母體設定                                           | $\text{Cov}(X_1, X_2) = 0$（兩者不相關）                                                                                                                                                  | $\text{Cov}(X_1, X_2) \neq 0$（兩者相關）                                                                                                                                       |
| :--------------------------------------------- | :--------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | :------------------------------------------------------------------------------------------------------------------------------------------------------------------------ |
| **$\beta_2 = 0$**<br>（$X_2$ 對 $Y$ 無影響，無關變數）    | **不偏性**：$\tilde{\beta}_1$ 不偏且具一致性。<br>**精準度**：$\text{se}(\tilde{\beta}_1) \approx \text{se}(\hat{\beta}_1)$。<br>**結論**：**中性控制（Neutral Control）**，放不放皆可。                            | **不偏性**：$\tilde{\beta}_1$ 不偏且具一致性。<br>**精準度**：$\text{se}(\tilde{\beta}_1) < \text{se}(\hat{\beta}_1)$。<br>**結論**：**精準度的不良控制（Bad Control for Precision）**，不應納入（避免共線性傷害效率）。 |
| **$\beta_2 \neq 0$**<br>（$X_2$ 對 $Y$ 有影響，實質變數） | **不偏性**：$\tilde{\beta}_1$ 不偏且具一致性。<br>**精準度**：$\text{se}(\hat{\beta}_1) < \text{se}(\tilde{\beta}_1)$。<br>**結論**：**精準度的優良控制（Good Control for Precision）**，建議納入（吸收誤差降低 $\sigma^2$）。 | **不偏性**：$\tilde{\beta}_1$ **偏誤且不一致（存在 OVB）**！<br>**精準度**：長迴歸 $\hat{\beta}_1$ 才能恢復不偏。<br>**結論**：**OVB 的關鍵優良控制（Good Control for OVB）**，**非納入不可！**                           |

### 深度權衡解析

1. **左上角（無關且獨立）**：加了 $X_2$ 純粹浪費 1 個自由度，但若樣本數夠大，影響微乎其微。
2. **右上角（無關但相關）**：$X_2$ 對預測 $Y$ 毫無貢獻，卻因為與 $X_1$ 相關而導致 $R_1^2 > 0$，無端膨脹了 $X_1$ 的變異數（$VIF > 1$）。此時控制 $X_2$ 屬於「自討苦吃」。
3. **左下角（正交但具解釋力）**：在隨機分派實驗（RCT）中常出現。因為隨機分派使處置變數 $X_1$ 與受試者背景特徵 $X_2$ 正交（$\text{Cov}(X_1, X_2) = 0$），所以不放 $X_2$ 也不會有偏誤；但放了 $X_2$ 可以幫忙解釋應變數的變異，大幅壓低誤差變異數 $\sigma^2$，進而縮小標準誤，讓檢定力（Power）大幅提升！
4. **右下角（經典 OVB 困境）**：$X_2$ 同時牽涉 $X_1$ 與 $Y$（混淆變數 Confounder），若不控制必死無疑（估計量根本不偏不一致），因此必須控制。

> **直觀說明**  
> 控制變數不是「多多益善」，也不是「越少越好」。好控制能幫你「抵擋偏誤」或「過濾雜訊」；壞控制卻會「無端製造多重共線性」，甚至在因果推論中製造出假相關。

---

## 13. Good Controls vs Bad Controls

在因果推論現代計量學中，控制變數被嚴格區分為**好控制（Good Controls）** 與**壞控制（Bad Controls）**。這超越了傳統代數的 $R^2$ 視角，必須引入因果圖（DAG / Directed Acyclic Graph）邏輯。

### 定義對照

- **Good Controls（好控制變數）**：
  通常是**處置前變數（Pre-treatment Variables / Confounders）**。這些特徵在核心處置（Treatment）發生之前就已經確定，是處置變數與結果變數的共同原因。控制它們可以**阻斷後門混淆路徑（Backdoor Path）**，消除選擇偏誤。
- **Bad Controls（壞控制變數）**：
  通常是**處置後變數（Post-treatment Variables）**。這些變數本身是處置變數的結果，或者受到未觀察干擾項的共同影響。控制它們會造成以下兩種因果災難：
  1. **中介變數偏誤（Mediator / Overcontrolling Bias）**：吸收了處置的主要傳導途徑。
  2. **碰撞變數偏誤（Collider Stratification Bias）**：在原本獨立的因果路徑之間人為製造偽相關。

---

### 實證範例 1：就業培訓計畫（Job Training Program）

評估 1997 年實施的就業培訓計畫對 1998 年收入的因果效果（講義 Slide 22-23）：

#### 模型 (1)：未控制處置前變數的短迴歸
$$\widehat{\text{earn98}} = 10.61 - 2.05\,\text{train}, \qquad n = 1130, \quad R^2 = 0.016$$
- **估計結果**：參加培訓的人，隔年收入居然顯著減少 $2050$ 美元（$\hat{\beta}_1 = -2.05$）！
- **原因**：嚴重的**非隨機選擇偏誤（Nonrandom Selection into Participation）**。原本失業、收入偏低、教育水準較差的弱勢族群，更有動機報名參加培訓。

#### 模型 (2)：控制處置前變數（Good Controls）
納入受訓前的 1996 年工資（$\text{earn96}$）、教育程度（$\text{educ}$）、年齡（$\text{age}$）與婚姻狀況（$\text{married}$）：
$$\widehat{\text{earn98}} = 4.67 + 2.41\,\text{train} + 0.373\,\text{earn96} + 0.363\,\text{educ} - 0.181\,\text{age} + 2.48\,\text{married}, \quad R^2 = 0.405$$
- **估計結果**：一旦控制了處置前特徵，$\hat{\beta}_1$ 戲劇性翻盤為 $+2.41$（顯著提升收入 2410 美元）！
- **因果機制**：
  $$\text{train} \longleftarrow \underbrace{\text{Pre-treatment Variables (earn96, educ, age)}}_{\text{混淆變數（Confounders）}} \longrightarrow \text{earn98}$$
  控制這些處置前變數阻斷了混淆路徑，恢復了因果效應。

#### 為什麼不能控制 1998 年工作時數（hours98）？
若在模型中額外加入 1998 年的總工作時數 $\text{hours98}$：

```
[機制 1：中介變數 (Mediator)]
train ────────► hours98 ────────► earn98
  └─────────────────────────────────▲
            直接效果 (工資率)
```
- **過度控制偏誤**：培訓計畫提升收入的主要機制，正是透過幫助失業者找到全職工作（增加工時）。若固定工時不變（$\Delta \text{hours98} = 0$），等於人為閹割了培訓計畫最核心的成效管道！

```
[機制 2：碰撞變數 (Collider)]
train ────────► hours98 ◄──────── u (未觀察的動機、企圖心)
                   │                │
                   ▼                ▼
                [固定] ────────► earn98
```
- **碰撞變數偏誤**：工作時數同時受到「是否受訓」與「個人未觀察之企圖心 $u$」的影響，因此 $\text{hours98}$ 是一個碰撞變數（Collider）。一旦控制了 $\text{hours98}$，會在原本不相關的 $\text{train}$ 與未觀察誤差項 $u$ 之間**人為製造負相關**（例如：一個參加培訓但工時依然很低的人，必定是因為企圖心極度低落），引發嚴重的條件選擇偏誤！

---

### 實證範例 2：四年級班級規模（classsize4）對數學成績（math4）

講義 Slide 24 給出教育經濟學經典範例：

$$\text{math4} = \beta_0 + \beta_1\,\text{classsize4} + \beta_2\,\text{math3} + \beta_3\,\log(\text{income}) + \beta_4\,\text{motheduc} + \beta_5\,\text{fatheduc} + u$$

1. **Good Controls**：
   - 三年級數學成績（$\text{math3}$）、家庭所得（$\log(\text{income})$）、父母教育程度（$\text{motheduc}, \text{fatheduc}$）。
   - 這些全都是四年級編班**之前**已確定的特徵，控制它們能消除「富裕學區班級較小且原本成績就較好」的後門偏誤。

2. **Bad Controls：納入四年級自然成績（science4）**
   為什麼不能把四年級的自然成績 $\text{science4}$ 放進去？
   - **中介變數角度**：縮小班級規模改善了學生的專注力與通識認知能力，進而同時提升了自然與數學成績（$\text{classsize4} \to \text{science4} \to \text{math4}$）。
   - **碰撞變數角度**：自然成績受到班級規模與「個人天賦、考試當天健康狀態 $u$」共同決定（$\text{classsize4} \to \text{science4} \leftarrow u \to \text{math4}$）。控制了 $\text{science4}$ 會打開通往未觀察誤差 $u$ 的虛假路徑！

### 嚴厲警告：追求高 $R^2$ 是誤加壞控制的元兇！

在上述兩個例子中，如果你把 $\text{hours98}$ 加入收入模型，或者把 $\text{science4}$ 加入數學模型，$R^2$ **保證會暴增**（因為工時與收入、自然與數學成績高度相關）！

> **直觀說明**  
> 「追求高 $R^2$ 是實證研究者誤加 bad controls 的最大元兇！」  
> $R^2$ 衡量的是純粹的**統計預測力（Prediction）**，不是**因果效應（Causality）**。如果你只想預測一個人的收入，知道他的工時非常有用；但如果你想評估職業培訓的政策因果效益，加入工時就會徹底毀滅因果推論。千萬不要為了讓 $R^2$ 數字好看，出賣了自己的因果靈魂！

---

## 14. Gauss-Markov 定理（Theorem 3.4）

### BLUE 的定義與拆解

在滿足古典假設下，OLS 估計量在所有線性不偏估計量中具有**最小變異數**。這項至高無上的性質被封為 **BLUE（Best Linear Unbiased Estimator）**：

|  字母   | 原文                 | 統計意義與正式要求                                                                                                     |
| :---: | :----------------- | :------------------------------------------------------------------------------------------------------------ |
| **B** | **Best**（最佳）       | 在所有競爭估計量中擁有**最小的抽樣變異數（Minimum Variance）**，代表估計最有效率、最穩定。                                                       |
| **L** | **Linear**（線性）     | 估計量是應變數樣本值 $Y_i$ 的**線性組合**：$\tilde{\beta}_j = \sum_{i=1}^n w_{ij} Y_i$（其中權重 $w_{ij}$ 僅取決於自變數矩陣 $\mathbf{X}$）。 |
| **U** | **Unbiased**（不偏）   | 在重複抽樣下，估計量的期望值嚴格等於母體真實母數：$E[\tilde{\beta}_j] = \beta_j$。                                                      |
| **E** | **Estimator**（估計量） | 從樣本資料推估母體未知母數的數學規則或演算法。                                                                                       |

### 定理陳述（Theorem 3.4: Gauss-Markov Theorem）

> **定理 3.4（高斯-馬可夫定理, Gauss-Markov Theorem）**  
> 若滿足高斯-馬可夫假設 **MLR.1 至 MLR.5**，則 OLS 估計量 $\hat{\beta}_0, \hat{\beta}_1, \dots, \hat{\beta}_k$ 是母數 $\beta_0, \beta_1, \dots, \beta_k$ 的**最佳線性不偏估計量（BLUE）**。  
> 亦即，給定自變數 $\mathbf{X}$，對任何其他的線性不偏估計量 $\tilde{\beta}_j = \sum_{i=1}^n w_{ij} Y_i$（滿足 $E[\tilde{\beta}_j \mid \mathbf{X}] = \beta_j$），其變異數必定不小於 OLS 估計量的變異數：
> $$\text{Var}(\hat{\beta}_j \mid \mathbf{X}) \le \text{Var}(\tilde{\beta}_j \mid \mathbf{X}), \quad \forall j = 0, 1, \dots, k$$

### 違反 MLR.5（異質變異數）的後果

高斯-馬可夫定理的成立，高度依賴於 **MLR.5（同質變異數假定）**：
1. **不偏性依然成立**：即使存在異質變異數（Heteroskedasticity，即 $\text{Var}(u \mid \mathbf{X})$ 不是常數），定理 3.1 的證明過程完全沒有用到 MLR.5。因此 OLS 估計量**依然是不偏且一致的**。
2. **不再是 BLUE**：一旦出現異質變異數，OLS 就**失去了「最小變異數」的王冠**！存在其他加權最小平方法（Weighted Least Squares, WLS）或廣義最小平方法（GLS），其變異數小於 OLS。
3. **標準誤失效**：在異質變異數下，定理 3.2 的傳統標準誤公式 $\text{se}(\hat{\beta}_j)$ 會產生偏差，導致 $t$ 檢定和信賴區間完全不可信，必須改用 White 異質變異數穩健標準誤（Robust Standard Errors）。

> **直觀說明**  
> 「在所有『公正且結構簡單的估計方法』中，OLS 的估計最穩定。」  
> 「公正」代表不偏（沒有系統性偏見），「結構簡單」代表線性（計算快速穩定）。高斯-馬可夫定理告訴我們：只要世界滿足 MLR.1–5，在所有不偏的線性工具中，絕對沒有任何其他方法比 OLS 更精準、更不容易抖動！

---

## 總結核心架構圖

```
                    ┌─────────────────────────┐
                    │  多元線性迴歸模型 (MLR) │
                    │   Y = X'β + u (MLR.1)   │
                    └────────────┬────────────┘
                                 │
                 ┌───────────────┴───────────────┐
                 ▼                               ▼
       ┌──────────────────┐            ┌──────────────────┐
       │  代數與幾何運算  │            │  古典統計假設    │
       │ (無須母體假設)   │            │ (MLR.1 - MLR.5)  │
       └─────────┬────────┘            └─────────┬────────┘
                 │                               │
        ┌────────┴────────┐             ┌────────┴────────┐
        ▼                 ▼             ▼                 ▼
 ┌─────────────┐   ┌─────────────┐ ┌─────────────┐ ┌─────────────┐
 │ OLS 一階條件│   │ Partial-Out │ │  不偏性     │ │ 變異數與BLUE│
 │  k+1 個 FOC │   │  FWL 定理   │ │(MLR.1-MLR.4)│ │  (加MLR.5)  │
 └──────┬──────┘   └──────┬──────┘ └──────┬──────┘ └──────┬──────┘
        │                 │               │               │
        ▼                 ▼               ▼               ▼
 ┌─────────────┐   ┌─────────────┐ ┌─────────────┐ ┌─────────────┐
 │ 5 條代數性質│   │  偏效果解讀 │ │   OVB 公式  │ │Gauss-Markov │
 │ ∑û=0, ∑Xû=0 │   │Ceteris Pari.│ │  β₂ × δ₁    │ │   定理 3.4   │
 └─────────────┘   └─────────────┘ └──────┬──────┘ └─────────────┘
                                          │
                                          ▼
                                   ┌─────────────┐
                                   │Good Controls│
                                   │vs. Bad Cont.│
                                   └─────────────┘
```
