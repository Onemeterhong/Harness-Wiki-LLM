---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit9
aliases:
  - 多元迴歸進階議題
  - Beta係數
  - 標準化係數
  - 對數預測
  - 交互作用項
  - 平均偏效果
  - APE
up: "[[計量經濟學索引]]"
related: "[[Unit5_多元線性迴歸估計整理]]"
---

# Unit 9：多元迴歸分析——進階議題（Further Issues）概念整理

> **來源**：Introductory Econometrics I — Unit 9: Multiple Regression Analysis: Further Issues  
> Instructor: Jen-Che Liao｜National Chengchi University｜December 10, 2026  
> 參考教材：Wooldridge Chapter 6

---

## 目錄

1. [資料縮放與標準化係數（Data Scaling & Beta Coefficients）](#1-資料縮放與標準化係數data-scaling--beta-coefficients)
2. [對數模型的近似與精確百分比變動](#2-對數模型的近似與精確百分比變動)
3. [預測 $\log(Y)$ 模型的原始水準 $Y$](#3-預測-logy-模型的原始水準-y)
4. [二次式與交互作用項（Quadratics & Interactions）](#4-二次式與交互作用項quadratics--interactions)
5. [平均偏效果（APE）與假設檢定](#5-平均偏效果ape與假設檢定)
6. [過度控制與控制變數的選擇（Control or Not Control）](#6-過度控制與控制變數的選擇control-or-not-control)
7. [總結核心架構圖](#7-總結核心架構圖)

---

## 1. 資料縮放與標準化係數（Data Scaling & Beta Coefficients）

在實證研究中，我們常會改變變數的衡量單位（例如把體重從盎司換成磅、所得從元換成萬元），或將所有變數標準化以便比較不同解釋變數的相對重要性。這些縮放動作對迴歸係數、標準誤、$t$ 統計量與 $R^2$ 有著嚴格且可預測的數學規律。

### 1.1 一般線性資料縮放（Effects of Data Scaling）

考慮母體與樣本設定：母親吸菸量（$\text{cigs}$，支/天）對新生兒出生體重（$\text{bwght}$，盎司 oz）之迴歸：

$$(1)\quad \text{bwght}_i = \hat{\beta}_0 + \hat{\beta}_1 \text{cigs}_i + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$

#### 情形 A：縮放應變數 $Y$（例如盎司換成磅，$1 \text{ lb} = 16 \text{ oz}$，令 $Y_i^* = \text{bwght}_i / 16$）

將方程式 $(1)$ 兩邊同除以常數 $c = 16$：

$$(2)\quad \underbrace{\frac{\text{bwght}_i}{16}}_{\text{單位：磅 (lbs)}} = \frac{\hat{\beta}_0}{16} + \frac{\hat{\beta}_1}{16}\,\text{cigs}_i + \frac{\hat{\beta}_2}{16}\,\text{faminc}_i + \frac{\hat{u}_i}{16}$$

由 OLS 的目標函數 $\min \sum (Y_i/c - b_0^* - b_1^* X_{i1} - b_2^* X_{i2})^2 = \frac{1}{c^2} \min \sum (Y_i - c b_0^* - c b_1^* X_{i1} - c b_2^* X_{i2})^2$ 可知：
- **新的截距、所有斜率係數、標準誤與殘差**，全部精確縮小為原來的 $\frac{1}{c}$（此處為 $\frac{1}{16}$）。
- **$t$ 統計量不變**：
  $$t_j^* = \frac{\hat{\beta}_j^*}{\text{se}(\hat{\beta}_j^*)} = \frac{\hat{\beta}_j / c}{\text{se}(\hat{\beta}_j) / c} = \frac{\hat{\beta}_j}{\text{se}(\hat{\beta}_j)} = t_j$$
- **$R^2$ 不變**：
  $$R^{2*} = 1 - \frac{SSR^*}{SST^*} = 1 - \frac{SSR / c^2}{SST / c^2} = 1 - \frac{SSR}{SST} = R^2$$

#### 情形 B：縮放特定自變數 $X_1$（例如支數換成包數，$1 \text{ pack} = 20 \text{ cigs}$，令 $X_{i1}^* = \text{cigs}_i / 20$）

利用恆等變換 $\hat{\beta}_1 \text{cigs}_i = (20\hat{\beta}_1)\frac{\text{cigs}_i}{20}$，改寫方程式 $(1)$：

$$(3)\quad \text{bwght}_i = \hat{\beta}_0 + (20\hat{\beta}_1)\underbrace{\frac{\text{cigs}_i}{20}}_{\text{單位：包 (packs)}} + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$

- **該自變數的斜率係數與標準誤**同時放大為原來的 $d$ 倍（此處為 $20$ 倍），因為每多抽「一包（20 支）」的影響當然是每多抽「一支」的 20 倍！
- **截距 $\hat{\beta}_0$、其他變數係數 $\hat{\beta}_2$、殘差 $\hat{u}_i$、所有 $t$ 統計量及 $R^2$ 完全不變**。

### 1.2 對數變數的單位縮放（Changing Log Variables）

當變數以**自然對數**形式進入迴歸時，單位縮放的表現極為優雅——它完全不會改變任何斜率！

1. **縮放對數應變數 $\log(Y / c)$**：
   由對數性質 $\log(Y_i / 16) = \log(Y_i) - \log(16)$，代入模型：
   $$\log(\text{bwght}_i) = \hat{\beta}_0 + \hat{\beta}_1 \text{cigs}_i + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$
   兩邊同減 $\log(16)$：
   $$\log\!\left(\frac{\text{bwght}_i}{16}\right) = \underbrace{\big(\hat{\beta}_0 - \log(16)\big)}_{\text{新截距}} + \hat{\beta}_1 \text{cigs}_i + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$

2. **縮放對數自變數 $\log(X_1 / d)$**：
   利用 $\log(\text{cigs}_i) = \log(20) + \log(\text{cigs}_i / 20)$ 代入模型：
   $$\log(\text{bwght}_i) = \hat{\beta}_0 + \hat{\beta}_1 \log(\text{cigs}_i) + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$
   $$= \underbrace{\big(\hat{\beta}_0 + \hat{\beta}_1 \log(20)\big)}_{\text{新截距}} + \hat{\beta}_1 \log\!\left(\frac{\text{cigs}_i}{20}\right) + \hat{\beta}_2 \text{faminc}_i + \hat{u}_i$$

#### 單位縮放影響總結表

| 縮放方式 | 截距 $\hat{\beta}_0$ | 該變數斜率 $\hat{\beta}_j$ | 其他斜率 | 標準誤 $\text{se}(\hat{\beta}_j)$ | $t$ 值、$p$ 值、$R^2$ |
|:---|:---:|:---:|:---:|:---:|:---:|
| **$Y \to Y / c$** | $\div c$ | $\div c$ | $\div c$ | $\div c$ | **不變** |
| **$X_j \to X_j / d$** | 不變 | $\times d$ | 不變 | $\times d$ | **不變** |
| **$\log(Y) \to \log(Y/c)$** | $-\log(c)$ | 不變 | 不變 | 不變 | **不變** |
| **$\log(X_j) \to \log(X_j/d)$** | $+\hat{\beta}_j \log(d)$ | 不變 | 不變 | 不變 | **不變** |

### 1.3 標準化變數與 Beta 係數（Standardizing Variables / Beta Coefficients）

當模型中的變數單位截然不同（例如一氧化氮濃度 ppm、犯罪率、房間數、距離英里），我們無法直接比較原始斜率 $\hat{\beta}_j$ 的大小。此時可以透過**標準化（$z$-score 轉換）**，讓所有變數站在同一條標準差尺規上。

#### 完整推導：標準化係數（Beta Coefficients）

**步驟 1：寫出樣本估計式與樣本平均點恆等式**

由 [[Unit5_多元線性迴歸估計整理]] OLS 代數性質 5，迴歸超平面必通過樣本平均點：

$$Y_i = \hat{\beta}_0 + \sum_{j=1}^k \hat{\beta}_j X_{ij} + \hat{u}_i, \qquad \bar{Y} = \hat{\beta}_0 + \sum_{j=1}^k \hat{\beta}_j \bar{X}_j$$

**步驟 2：兩式相減消去截距項 $\hat{\beta}_0$**

$$Y_i - \bar{Y} = \sum_{j=1}^k \hat{\beta}_j (X_{ij} - \bar{X}_j) + \hat{u}_i$$

**步驟 3：兩邊同除以應變數樣本標準差 $\hat{\sigma}_y$**

$$\frac{Y_i - \bar{Y}}{\hat{\sigma}_y} = \sum_{j=1}^k \frac{\hat{\beta}_j}{\hat{\sigma}_y}(X_{ij} - \bar{X}_j) + \frac{\hat{u}_i}{\hat{\sigma}_y}$$

**步驟 4：在每一項分子分母同乘以該自變數的樣本標準差 $\hat{\sigma}_{x_j}$**

$$\underbrace{\frac{Y_i - \bar{Y}}{\hat{\sigma}_y}}_{\equiv \, Z_{y,i} \; (Y \text{ 的 } z\text{-score})} = \sum_{j=1}^k \underbrace{\left(\frac{\hat{\sigma}_{x_j}}{\hat{\sigma}_y}\hat{\beta}_j\right)}_{\equiv \, \hat{b}_j} \underbrace{\frac{X_{ij} - \bar{X}_j}{\hat{\sigma}_{x_j}}}_{\equiv \, Z_{x_j, i} \; (X_j \text{ 的 } z\text{-score})} + \underbrace{\frac{\hat{u}_i}{\hat{\sigma}_y}}_{\equiv \, \tilde{u}_i}$$

其中：

$$\hat{b}_j \equiv \frac{\hat{\sigma}_{x_j}}{\hat{\sigma}_y} \hat{\beta}_j, \qquad j = 1, \dots, k$$

稱為**標準化係數（Standardized Coefficients）**或 **Beta 係數（Beta Coefficients）**（注意：標準化迴歸**沒有截距項**，因為每個 $z$-score 的樣本平均均為 $0$）。

#### 係數詮釋

- **$\hat{b}_j$ 的意義**：在其他解釋變數保持固定下，當 $X_j$ 增加 **1 個樣本標準差**時，預測的 $Y$ 平均會改變 **$\hat{b}_j$ 個標準差**。
- **哪些不變、哪些變？**：係數（$\hat{b}_j$）與標準誤會改變（因為做了線性縮放），但 **$t$ 統計量、$p$ 值與 $R^2$ 完全不變**。

#### 範例：空氣污染對房價的影響

原始模型：

$$\text{price} = \beta_0 + \beta_1 \text{nox} + \beta_2 \text{crime} + \beta_3 \text{rooms} + \beta_4 \text{dist} + \beta_5 \text{stratio} + u$$

估計出的標準化迴歸為：

$$\widehat{z_{\text{price}}} = -0.340\, z_{\text{nox}} - 0.143\, z_{\text{crime}} + 0.514\, z_{\text{rooms}} - 0.235\, z_{\text{dist}} - 0.270\, z_{\text{stratio}}$$

- **跨變數比較**：一氧化氮污染（$\text{nox}$）的標準化效果（$|-0.340|$）大於犯罪率（$\text{crime}$，$|-0.143|$）；房屋房間數（$\text{rooms}$，$0.514$）在所有變數中擁有最大的標準化影響力。
- **使用提醒**：當你想回答「房間多一間，房價多幾美元？」這類具實際政策或市場金額意義的問題時，務必使用**未標準化（原始單位）**的模型。

> **直觀說明**  
> 資料縮放就像把體重從「公斤」換成「公克」——絕對數字變了一千倍，但一個人到底肥不肥、這項效果在統計上顯不顯著（$t$ 值與 $p$ 值），完全不會因為換了單位而改變。對數轉換更神奇：對數衡量的是「百分比變動」，百分比本身沒有單位，所以不管原本用元、萬元還是美元計價，斜率連數字都不會動！至於標準化 Beta 係數，則是把所有不同單位（年齡、美元、污染濃度）統一換成「各自標準差的倍數」，方便我們公平比較誰的影響力最大。

---

## 2. 對數模型的近似與精確百分比變動

當迴歸模型的應變數是 $\log(Y)$ 時（Log-level 或 Log-log 模型），我們常用 $100 \times \Delta \widehat{\log(Y)}$ 來近似 $Y$ 的百分比變動，但當變動幅度較大時，這層近似會失真。

### 2.1 近似式 vs. 精確式推導

考慮估計出的對數房價模型：

$$\widehat{\log(\text{price})} = 9.23 - 0.718 \log(\text{nox}) + 0.306\,\text{rooms}$$

當房間數增加 1 間（$\Delta \text{rooms} = 1$）時，配適對數房價的變動為：

$$\Delta \widehat{\log(\text{price})} = \log(\widehat{\text{price}}_1) - \log(\widehat{\text{price}}_0) = 0.306$$

#### 步驟 1：微積分一階近似法（僅適用小變動）

利用 $\log(1 + r) \approx r$（當 $|r|$ 很小時）：

$$\Delta \widehat{\log(Y)} = \log\!\left(\frac{\hat{Y}_1}{\hat{Y}_0}\right) = \log\!\left(1 + \frac{\hat{Y}_1 - \hat{Y}_0}{\hat{Y}_0}\right) \approx \frac{\hat{Y}_1 - \hat{Y}_0}{\hat{Y}_0}$$

故：

$$\%\Delta \widehat{\text{price}} \approx 100 \times \Delta \widehat{\log(\text{price})} = 100 \times 0.306 = 30.6\%$$

#### 步驟 2：精確百分比變動推導

直接對 $\log(\hat{Y}_1 / \hat{Y}_0) = \Delta \widehat{\log(Y)}$ 兩邊取自然指數 $\exp(\cdot)$：

$$\frac{\hat{Y}_1}{\hat{Y}_0} = \exp\big(\Delta \widehat{\log(Y)}\big) \implies \frac{\hat{Y}_1 - \hat{Y}_0}{\hat{Y}_0} = \exp\big(\Delta \widehat{\log(Y)}\big) - 1$$

乘以 100 即得精確百分比變動公式：

$$\boxed{\%\Delta \hat{Y} = \Big[\exp\big(\Delta \widehat{\log(Y)}\big) - 1\Big] \times 100\%}$$

代回上例：

$$\%\Delta \widehat{\text{price}} = \big[\exp(0.306) - 1\big] \times 100\% = (1.358 - 1) \times 100\% = 35.8\%$$

#### 經驗警戒線

當 $|\Delta \widehat{\log(Y)}| > 0.3$ 時（如此例中的 $0.306$），近似值 $30.6\%$ 與精確值 $35.8\%$ 已相差超過 5 個百分點，此時**不應再使用近似公式**，必須採用精確的指數轉換公式。

> **直觀說明**  
> 近似公式 $100 \times \hat{\beta}$ 就像算「單利」，而真實的對數增長是「複利（連續複利）」！當變動只有 $1\%$ 或 $2\%$ 時，單利與複利幾乎沒差；但當變動高達 $30\%$ 時，複利的滾雪球效應就會顯現出來（$\exp(0.306) - 1 = 35.8\%$），這時再套用近似公式就會明顯低估真實的成長幅度。

---

## 3. 預測 $\log(Y)$ 模型的原始水準 $Y$

假設我們跑完對數線性迴歸：

$$\widehat{\log(Y)} = \hat{\beta}_0 + \hat{\beta}_1 X_1 + \cdots + \hat{\beta}_k X_k$$

現在給定一組自變數 $\mathbf{X}$，我們想預測**原始水準 $Y$ 的條件期望值 $E[Y \mid \mathbf{X}]$**。

### 3.1 為什麼直接取指數 $\exp(\widehat{\log Y})$ 會系統性低估？

直覺上很容易寫出「天真預測（Naive Prediction）」：$\hat{Y}_{\text{naive}} = \exp(\widehat{\log Y})$。然而這會**系統性低估** $E[Y \mid \mathbf{X}]$！

#### 嚴格證明（Jensen 不等式）

從真實模型出發：

$$\log(Y) = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k + u$$

兩邊取自然指數，把加法的誤差項變成**乘積項**：

$$Y = \exp(\beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k + u) = \exp(u) \cdot \exp(\beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k)$$

在條件於 $\mathbf{X}$ 取期望值（假設 $u$ 與 $\mathbf{X}$ 獨立且 $E[u] = 0$）：

$$E[Y \mid \mathbf{X}] = E[\exp(u) \mid \mathbf{X}] \cdot \exp(\beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k)$$

由於函數 $g(u) = \exp(u)$ 是**嚴格凸函數（Strictly Convex，$g''(u) = e^u > 0$）**，根據 **Jensen 不等式**：

$$E[\exp(u)] > \exp(E[u]) = \exp(0) = 1 \quad (\text{只要 } \text{Var}(u) > 0)$$

因此，天真預測少乘了這個嚴格大於 1 的因子 $E[\exp(u)]$，導致它預測出的其實是**條件中位數**（而非條件平均數 $E[Y \mid \mathbf{X}]$），必然系統性低估 $E[Y \mid \mathbf{X}]$！

### 3.2 修正預測的兩種方法

#### 方法一：在 CLM 常態假設下（對數常態分配推導）

假設對數模型滿足 **MLR.1–6**（即 $u \mid \mathbf{X} \sim N(0, \sigma^2)$），則：

$$\log(Y) \mid \mathbf{X} \sim N(\mu, \sigma^2), \qquad \text{其中 } \mu \equiv \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k$$

這代表 $Y \mid \mathbf{X}$ 服從**對數常態分配（Lognormal Distribution）**：$Y \mid \mathbf{X} \sim LN(\mu, \sigma^2)$。

**推導 $E[\exp(u)] = \exp(\sigma^2 / 2)$**：

已知 $u \sim N(0, \sigma^2)$，計算 $E[e^u]$（利用積分配方或標準常態動差生成函數 $M_u(t) = E[e^{tu}] = e^{\frac{1}{2}\sigma^2 t^2}$）：

$$E[e^u] = \int_{-\infty}^{\infty} e^u \frac{1}{\sqrt{2\pi}\sigma} e^{-\frac{u^2}{2\sigma^2}} \,du = \int_{-\infty}^{\infty} \frac{1}{\sqrt{2\pi}\sigma} e^{-\frac{u^2 - 2\sigma^2 u}{2\sigma^2}} \,du$$

對指數內的分子配方 $u^2 - 2\sigma^2 u = (u - \sigma^2)^2 - \sigma^4$：

$$= e^{\frac{\sigma^4}{2\sigma^2}} \underbrace{\int_{-\infty}^{\infty} \frac{1}{\sqrt{2\pi}\sigma} e^{-\frac{(u - \sigma^2)^2}{2\sigma^2}} \,du}_{= \, 1 \; (\text{常態 } N(\sigma^2, \sigma^2) \text{ 密度積分})} = \exp\!\left(\frac{\sigma^2}{2}\right)$$

代回條件期望值：

$$E[Y \mid \mathbf{X}] = \exp\!\left(\frac{\sigma^2}{2}\right) \exp(\beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k)$$

用 $\hat{\sigma}^2 = SSR / (n - k - 1)$ 與 $\hat{\boldsymbol{\beta}}$ 代入，即得**常態假設下的修正預測式**：

$$\hat{Y} = \underbrace{\exp\!\left(\frac{\hat{\sigma}^2}{2}\right)}_{> \, \exp(0) = 1} \exp(\hat{\beta}_0 + \hat{\beta}_1 X_1 + \cdots + \hat{\beta}_k X_k)$$

#### 方法二：無母數修正法（Duan's Smearing Estimate，不需常態假設）

如果我們不願意假設 $u$ 服從常態分配（僅假設 $u \perp\!\!\!\perp \mathbf{X}$），仍可利用 $E[Y \mid \mathbf{X}] = E[\exp(u)] \exp(\mathbf{X}'\boldsymbol{\beta})$，並根據大數法則（WLLN），直接用樣本殘差指數平均去一致估計 $E[\exp(u)]$：

$$\hat{\alpha}_0 \equiv \frac{1}{n}\sum_{i=1}^n \exp(\hat{u}_i) \xrightarrow{p} E[\exp(u)]$$

由此得到**無母數修正預測式**（講義標記為 `(#)`）：

$$\boxed{\hat{Y}_i = \left(\frac{1}{n}\sum_{m=1}^n \exp(\hat{u}_m)\right) \exp(\hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \cdots + \hat{\beta}_k X_{ik})}$$

### 3.3 範例：Example 6.7 預測 CEO 薪資

使用 CEOSAL2 資料集估計得：

$$\widehat{\log(\text{salary})} = \underset{(0.257)}{4.504} + \underset{(0.039)}{0.163}\log(\text{sales}) + \underset{(0.050)}{0.109}\log(\text{mktval}) + \underset{(0.053)}{0.0117}\,\text{ceoten}, \qquad n = 177, \; R^2 = 0.318$$

給定一家公司條件：$\text{sales} = 5000$、$\text{mktval} = 10000$、$\text{ceoten} = 10$：

1. **天真預測（直接取指數）**：
   $$\exp\big(\widehat{\log(\text{salary})}\big) = \exp\big(4.504 + 0.163\log(5000) + 0.109\log(10000) + 0.0117 \times 10\big) \approx 1110.983$$
2. **使用修正公式 `(#)`（乘上 Smearing 因子 $\frac{1}{n}\sum \exp(\hat{u}_i)$）**：
   $$\hat{Y} \approx 1262.077$$

兩者相差超過 $13.6\%$！若直接用天真預測，會嚴重低估企業預期要支付的 CEO 薪資水準。

> **直觀說明**  
> 為什麼取指數不能直接把 $u=0$ 代進去？因為指數函數是一條**向右上方急劇彎曲的翹翹板**！想像誤差 $u$ 一半機率是 $+0.5$、一半機率是 $-0.5$（平均為 0）。取指數後，$e^{+0.5} \approx 1.65$ 而 $e^{-0.5} \approx 0.61$，兩者平均是 $(1.65 + 0.61)/2 = 1.13 > 1$！正向誤差被指數放大的威力，遠大於負向誤差被縮小的幅度。因此，只要先把 $\log(Y)$ 估出來再轉回原單位，就必須補乘上那個「大於 1 的放大修正因子」（$\exp(\hat{\sigma}^2/2)$ 或樣本平均 $\frac{1}{n}\sum e^{\hat{u}_i}$），才能拉回正確的平均值。

---

## 4. 二次式與交互作用項（Quadratics & Interactions）

在 MLR.1 的參數線性架構下，我們可以透過放入自變數的**二次項**或**交互作用乘積項**，來捕捉「邊際效果遞增／遞減」以及「某變數的效果會隨另一個變數水準而改變」的非線性現象。

### 4.1 二次式迴歸模型（Regression with Quadratics）

以工作經驗對薪資的倒 U 型生命週期曲線為例：

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{exper} + \beta_2 \text{exper}^2 + u$$

#### 步驟 1：推導偏效果（Partial Effect）

假設 $E[u \mid \text{exper}] = 0$，對條件期望值求 $\text{exper}$ 的一階偏導數：

$$\frac{\partial E[\log(\text{wage}) \mid \text{exper}]}{\partial \text{exper}} = \beta_1 + 2\beta_2\,\text{exper}$$

- 偏效果不再是一個常數，而是隨著個人目前擁有的工作經驗 $\text{exper}$ 而線性變化！
- 若 $\beta_2 < 0$，代表工作經驗有**邊際報酬遞減**（年輕時多一年經驗加薪幅度大，年長後加薪趨緩甚至轉負）。

#### 步驟 2：求算轉折點（Turning Point）

當 $\beta_2 \neq 0$ 時，令一階偏導數等於零，解出曲線的轉折點 $\text{exper}^*$：

$$\beta_1 + 2\beta_2\,\text{exper}^* = 0 \implies \boxed{\text{exper}^* = -\frac{\beta_1}{2\beta_2}}$$

#### 步驟 3：檢驗極大值與正半軸條件

- 要讓轉折點是一個**極大值（Maximum，倒 U 型頂點）**，二階導數 $\frac{\partial^2 E[\log(\text{wage}) \mid \text{exper}]}{\partial \text{exper}^2} = 2\beta_2$ 必須小於 $0$，即 **$\beta_2 < 0$**。
- 在 $\beta_2 < 0$ 下，要讓工作經驗的轉折點落在有意義的正數區間（$\text{exper}^* = -\frac{\beta_1}{2\beta_2} > 0$），分子必須為正，即 **$\beta_1 > 0$**。
- 因此，**$\beta_1 > 0$ 且 $\beta_2 < 0$** 是薪資曲線呈現「在 $\text{exper}^* > 0$ 處達到最高峰」的必要條件。

### 4.2 交互作用項迴歸模型（Regressions with Interactions）

交互作用項常見的三種類型：**虛擬 × 虛擬（Dummy × Dummy）**、**虛擬 × 連續（Dummy × Continuous）**、**連續 × 連續（Continuous × Continuous）**。

#### 類型一：虛擬變數 × 連續變數（Dummy × Continuous）

**研究問題**：都市居民與鄉村居民的教育投資報酬率（RTE）是否不同？

在模型中同時納入虛擬變數 $\text{urban}$ 與交互作用項 $\text{urban} \times \text{educ}$：

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{educ} + \beta_2 \text{exper} + \beta_3 \text{tenure} + \beta_4 \text{urban} + \beta_5 (\text{urban} \times \text{educ}) + u$$

*(註：原講義第 13 頁排版誤將 $\text{urban}$ 與 $\text{urban} \times \text{educ}$ 的係數均寫為 $\beta_4$；數學上兩者應為獨立係數 $\beta_4$ 與 $\beta_5$，此處予以區分以避免混淆。)*

對 $\text{educ}$ 求偏導數，得估計的教育報酬率（RTE）：

$$\frac{\partial \widehat{\log(\text{wage})}}{\partial \text{educ}} = \hat{\beta}_1 + \hat{\beta}_5\,\text{urban}$$

- 鄉村居民（$\text{urban} = 0$）：教育報酬率 $= \hat{\beta}_1$。
- 都市居民（$\text{urban} = 1$）：教育報酬率 $= \hat{\beta}_1 + \hat{\beta}_5$。
- 兩者差異即為 $\hat{\beta}_5$，只需直接對 $\hat{\beta}_5$ 做 $t$ 檢定（$H_0: \beta_5 = 0$）即可判斷城鄉教育報酬率是否有顯著差異。

#### 類型二：連續變數 × 連續變數（Continuous × Continuous）

**研究問題**：教育報酬率是否隨年齡而變化？

$$\log(\text{wage}) = \beta_0 + \beta_1 \text{educ} + \beta_2 (\text{educ} \times \text{age}) + \beta_3 \text{age} + \beta_4 \text{exper} + u$$

*(重要實務原則：放入交互作用項 $\text{educ} \times \text{age}$ 時，務必同時保留兩個構成它的**主效果項** $\text{educ}$ 與 $\text{age}$，否則交互作用項會吸收主效果而產生設定偏誤。)*

對 $\text{educ}$ 求偏導數：

$$\frac{\partial E[\log(\text{wage}) \mid \text{educ}, \text{age}, \text{exper}]}{\partial \text{educ}} = \beta_1 + \beta_2\,\text{age}$$

- **$\beta_2 > 0$**：年齡越大，每多一年教育的邊際報酬率越高（互補效果）。
- **$\beta_2 < 0$**：年齡越大，教育的邊際報酬率越低（替代或折舊效果）。
- 我們可以輕鬆檢定 $H_0: \beta_2 = 0$ 來判斷交互作用是否統計顯著。

> **直觀說明**  
> 在傳統沒有交互作用項的線性模型裡，我們等於強迫假設「不論你住在都市還是鄉村、不管你 25 歲還是 55 歲，多讀一年書帶來的加薪百分比都一模一樣」。加上交互作用項，就像允許迴歸線的斜率根據另一項特徵「靈活轉動角度」——讓數據自己告訴我們教育與經驗、年齡或城鄉之間，到底是互相加乘還是互相抵銷。

---

## 5. 平均偏效果（APE）與假設檢定

當模型納入連續變數交互作用項（如 $\text{educ} \times \text{age}$）後，每個人的教育報酬率變成**因人而異（Individual-Specific）**：

$$\widehat{RTE}_i = \hat{\beta}_1 + \hat{\beta}_2\,\text{age}_i$$

問題來了：當我們想向讀者報告「整體而言，教育報酬率大約是多少？」以及「這個教育報酬率是否顯著異於零？」時，應該代哪一個 $\text{age}_i$ 值呢？

### 5.1 平均偏效果（Average Partial Effect, APE）

實證經濟學最常使用的總結指標是**平均偏效果（Average Partial Effect, APE）**——也就是先把樣本中每個人的個別偏效果算出來，再取全樣本平均：

$$\widehat{APE}_{\text{educ}} \equiv \frac{1}{n}\sum_{i=1}^n \widehat{RTE}_i = \frac{1}{n}\sum_{i=1}^n (\hat{\beta}_1 + \hat{\beta}_2\,\text{age}_i) = \hat{\beta}_1 + \hat{\beta}_2 \left(\frac{1}{n}\sum_{i=1}^n \text{age}_i\right) = \hat{\beta}_1 + \hat{\beta}_2\,\overline{\text{age}}$$

因為 $\widehat{RTE}_i$ 是 $\text{age}_i$ 的線性函數，所以「所有人的偏效果平均」恰好等於「代入樣本平均年齡 $\overline{\text{age}}$ 的偏效果」。

### 5.2 檢定 $H_0: APE_{\text{educ}} = 0$ 的兩種等價方法

我們想檢定：

$$H_0: APE_{\text{educ}} = \beta_1 + \beta_2\,\overline{\text{age}} = 0 \quad \text{vs.} \quad H_1: APE_{\text{educ}} \neq 0$$

#### 方法一：直接計算線性組合的標準誤

由變異數性質 $\text{Var}(A + cB) = \text{Var}(A) + c^2\text{Var}(B) + 2c\,\text{Cov}(A, B)$（將樣本平均 $\overline{\text{age}}$ 視為給定常數 $c$）：

$$\text{se}\big(\widehat{APE}_{\text{educ}}\big) = \text{se}\big(\hat{\beta}_1 + \hat{\beta}_2\,\overline{\text{age}}\big) = \sqrt{\widehat{\text{Var}}(\hat{\beta}_1) + \overline{\text{age}}^2\,\widehat{\text{Var}}(\hat{\beta}_2) + 2\,\overline{\text{age}}\,\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)}$$

對應的 $t$ 統計量為：

$$t = \frac{\widehat{APE}_{\text{educ}} - 0}{\text{se}\big(\widehat{APE}_{\text{educ}}\big)} = \frac{\hat{\beta}_1 + \hat{\beta}_2\,\overline{\text{age}}}{\sqrt{\widehat{\text{Var}}(\hat{\beta}_1) + \overline{\text{age}}^2\,\widehat{\text{Var}}(\hat{\beta}_2) + 2\,\overline{\text{age}}\,\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)}}$$

*(缺點：一般迴歸報表不會直接顯示 $\widehat{\text{Cov}}(\hat{\beta}_1, \hat{\beta}_2)$，手動計算不便。)*

#### 方法二：去中心化重新參數化（Centering Trick）

承襲 [[Unit6_多元迴歸推論整理]] 第 4.2 節的「模型重新參數化」巧思，我們只需把交互作用項中的 $\text{age}_i$ 先減去樣本平均 $\overline{\text{age}}$：

**完整推導**：從原模型出發，在右式加上又減去 $\beta_2\,\overline{\text{age}} \cdot \text{educ}$：

$$\log(\text{wage}) = \beta_0 + \beta_1\,\text{educ} + \beta_2\,\text{educ} \times \text{age} + \beta_3\,\text{age} + \beta_4\,\text{exper} + u$$

$$= \beta_0 + (\underbrace{\beta_1 + \beta_2\,\overline{\text{age}}}_{\equiv \, \alpha_1})\,\text{educ} + \underbrace{\beta_2}_{\equiv \, \alpha_2}\,\text{educ} \times (\text{age} - \overline{\text{age}}) + \beta_3\,\text{age} + \beta_4\,\text{exper} + u$$

改跑這條新迴歸：

$$\log(\text{wage}) = \alpha_0 + \alpha_1\,\text{educ} + \alpha_2\,\text{educ} \times (\text{age} - \overline{\text{age}}) + \alpha_3\,\text{age} + \alpha_4\,\text{exper} + u$$

**結果驗證**：
1. 在此新規格下，個別教育報酬率為：
   $$\widehat{RTE}_i = \hat{\alpha}_1 + \hat{\alpha}_2(\text{age}_i - \overline{\text{age}})$$
2. 因為這只是原解釋變數空間的可逆線性代換，OLS 配適值與殘差完全不變，且係數嚴格滿足 $\hat{\alpha}_1 = \hat{\beta}_1 + \hat{\beta}_2\,\overline{\text{age}}$！
3. 因此，軟體直接報表輸出的 **$\hat{\alpha}_1$ 就是 $\widehat{APE}_{\text{educ}}$**，而軟體自動算出的 **$\text{se}(\hat{\alpha}_1)$ 與 $t$ 值，分毫不差地就是 $\widehat{APE}_{\text{educ}}$ 的標準誤與 $t$ 檢定統計量**！完全免去手算共變異數的麻煩。

> **直觀說明**  
> 在原本含 $\text{educ}\times\text{age}$ 的迴歸中，孤立的 $\hat{\beta}_1$ 代表的是「年齡等於 **0 歲** 時的教育報酬率」——這在經濟上既荒謬又沒有意義！透過把年齡「減掉平均值（Centering）」，我們把基準點從「0 歲嬰兒」搬到了「平均年齡的成年人」身上，於是新報表上的主要係數 $\hat{\alpha}_1$ 立刻變成有實質意義的「平均教育報酬率」，連標準誤跟 $p$ 值都直接算好了，是一舉兩得的計量小魔法。

---

## 6. 過度控制與控制變數的選擇（Control or Not Control）

回顧 [[Unit5_多元線性迴歸估計整理]] 第 13 節的 **Good Controls vs. Bad Controls**，Unit 9 透過兩個實證案例再次強調：決定要不要放入某個控制變數，不能靠猜測或看 $R^2$ 有沒有變高，必須看它在因果鏈上的位置。

### 案例 1：不該控制的變數（Bad Control — 因果中介變數）

**研究問題**：評估州政府課徵啤酒稅（$\text{state beer tax}$）對交通事故死亡率（$\text{traffic fatalities}$）的政策效果。

因果傳導機制如下：

$$\text{state beer tax} \uparrow \;\implies\; \text{alcohol consumption \& drunk driving} \downarrow \;\implies\; \text{traffic fatalities} \downarrow$$

**問題：迴歸中應該控制「飲酒量（$\text{alcohol consumption}$）」嗎？**

- **答案：❌ 不應該控制！**
- **原因**：飲酒量與酒駕正是啤酒稅降低車禍死亡率的**核心傳導管道（Mediator / 因果結果）**。課徵啤酒稅的目的本來就是讓酒變貴、使人們少喝酒，進而減少酒駕車禍。如果你在迴歸裡控制住「飲酒量不變」，等於強迫比較「稅率不同但喝了一樣多酒的人」，直接把啤酒稅發揮作用的管道掐斷了，得到的係數會嚴重低估（甚至歸零）政策的真實總效果。

### 案例 2：應該控制的變數（Good Control — 精準外生控制變數）

**研究問題**：評估縣級平均啤酒價格（$\text{price}_c$）如何影響個人啤酒消費量（$\text{beercon}_i$）。

模型設定：

$$\text{beercon}_i = \beta_0 + \beta_1 \underbrace{\text{price}_c}_{\text{縣平均啤酒價格}} + \underbrace{\beta_2 \text{age}_i + \beta_3 \text{educ}_i + \cdots}_{\text{個人特徵}} + u_i$$

**問題：迴歸中應該控制「個人特徵（$\text{age}_i, \text{educ}_i$ 等）」嗎？**

- **答案：✅ 應該控制！**
- **兩大好處（且毫無 Bad Control 風險）**：
  1. **不會引發 Bad Control 偏誤**：個人的年齡、教育程度是在面對當前縣級啤酒價格之前就已經決定的（Pre-determined），啤酒價格的微幅波動不會反過來改變一個人的年齡或過去的學歷。
  2. **消除潛在 OVB + 提升估計精度**：如果不同縣市的平均年齡與教育水準恰好和當地的啤酒稅率／價格相關，控制它們能消除遺漏變數偏誤；就算它們與啤酒價格完全無關（類似隨機實驗情形），把這些強烈影響個人飲酒習慣的特徵從誤差項 $u_i$ 中抽離出來，也能大幅降低殘差變異數 $\sigma^2$，從而**縮小 $\text{se}(\hat{\beta}_1)$、提高檢定檢定力（Precision）**！

#### 控制變數判斷速查表

| 變數與核心研究變數 $X$ 的關係 | 是否該放入控制？ | 理由 |
|:---|:---:|:---|
| **同時影響 $X$ 與 $Y$ 的前置因子（Confounder）** | ✅ **必須控制** | 避免遺漏變數偏誤（OVB） |
| **只影響 $Y$ 的前置外生因子（Pre-determined）** | ✅ **建議控制** | 不造成偏誤，且能降低誤差變異 $\sigma^2$ 提升估計精度 |
| **受 $X$ 影響的因果中介或結果變數（Mediator / Outcome）** | ❌ **絕對不可控制** | 屬於 Bad Control，會阻斷真實因果路徑或開啟碰撞偏誤（Collider Bias） |

> **直觀說明**  
> 控制變數是一把雙面刃：對於**發生在政策／自變數之前的背景特徵**（如年齡、教育），控制它們只會讓你看得更清、算得更準；但對於**被政策／自變數改變之後才產生的中間反應**（如稅率提高後少喝的酒），控制它就像一邊踩油門一邊拉手煞車——你把原因產生的過程鎖死了，當然就看不出原因到底有多大效果。

---

## 7. 總結核心架構圖

### ASCII 知識架構圖

```
                ┌──────────────────────────────────────────────────────┐
                │      Unit 9：多元迴歸進階議題（Further Issues）       │
                └───────────────────────────┬──────────────────────────┘
                                            │
        ┌───────────────────┬───────────────┴───────────────┬───────────────────┐
        ▼                   ▼                               ▼                   ▼
┌───────────────┐   ┌───────────────┐               ┌───────────────┐   ┌───────────────┐
│ 1. 資料縮放    │   │ 2. 對數模型    │               │ 3. 非線性規格 │   │ 4. 控制選擇   │
│ 與標準化       │   │ 進階議題       │               │ 與 APE        │   │               │
└───────┬───────┘   └───────┬───────┘               └───────┬───────┘   └───────┬───────┘
        │                   │                               │                   │
        ├─ Y/c → β,se ÷ c   ├─ 精確 %ΔY                     ├─ 二次項           ├─ Bad Control
        ├─ X/d → β,se × d   │  [exp(Δlog Y)-1]×100%         │  轉折點 -β₁/2β₂   │  (中介變數如
        ├─ log 縮放只改截距  │  (|Δlog Y|>0.3 時必用)       ├─ 交互作用項       │   飲酒量勿控)
        └─ Beta 係數 b̂_j    └─ 預測 Y 時勿用 exp(l̂og Y)     │  Dummy×Cont      └─ Good Control
           =(σ̂_xj/σ̂_y)β̂_j      (Jensen 不等式會低估!)         │  Cont×Cont          (前置個人特徵
           (t, R², p 不變)     ├ 常態：× exp(σ̂²/2)           └─ APE = β̂₁+β̂₂X̄     應控制降 σ²)
                               └ 無母數：× (1/n)∑exp(û_i)      Centering Trick
                                                                直接讀出 se(APE)
```

### 跨單元知識橋接

| 前置單元概念 | Unit 9 的應用與延伸 |
|:---|:---|
| [[Unit4_簡單線性迴歸整理]] 四大對數形式 | 從基礎對數彈性延伸至「大變動時精確百分比公式 $\exp(\Delta \log Y)-1$」與「$\log(Y)$ 還原預測原水準 $Y$ 的 Jensen 偏誤修正」。 |
| [[Unit5_多元線性迴歸估計整理]] Good vs. Bad Controls | 透過「州啤酒稅 → 飲酒量 → 車禍」與「啤酒價格 → 消費量（控制個人特徵）」兩個具體案例，深化因果中介變數與前置外生控制變數的實務判斷。 |
| [[Unit6_多元迴歸推論整理]] 模型重新參數化（Model Reformulation） | 將「令 $\theta = \beta_1 - \beta_2$」的重新參數化技巧推廣到「對交互作用變數去中心化（$\text{age} - \overline{\text{age}}$）」，直接由迴歸報表讀取 $\widehat{APE}$ 及其標準誤。 |
| [[Unit7_OLS漸近理論整理]] 弱大數法則（WLLN） | 在不假設誤差常態下，使用樣本平均 $\frac{1}{n}\sum \exp(\hat{u}_i)$ 一致估計 Duan Smearing 修正因子 $E[\exp(u)]$。 |
