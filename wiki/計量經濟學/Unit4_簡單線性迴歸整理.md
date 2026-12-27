---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit4
aliases:
  - 簡單迴歸
  - OLS
  - 最小平方法
up: "[[計量經濟學索引]]"
related: "[[Unit3_數理統計基礎概念整理]]"
---

# Unit 4：簡單線性迴歸（SLR）概念整理

> **來源**：Introductory Econometrics I — Unit 4: Simple Regression Models  
> Instructor: Jen-Che Liao｜National Chengchi University｜Oct 8, 2026  
> 參考教材：Wooldridge Chapter 2

---

## 目錄

1. [簡單迴歸模型](#1-簡單迴歸模型)
2. [OLS 估計量的推導](#2-ols-估計量的推導)
3. [配適值與殘差](#3-配適值與殘差)
4. [OLS 的代數性質](#4-ols-的代數性質)
5. [配適度 R²](#5-配適度-r2)
6. [非線性模型規格](#6-非線性模型規格)
7. [SLR 假設計量框架（SLR.1–SLR.5）](#7-slr-假設計量框架slr1slr5)
8. [OLS 作為動差法（MM）](#8-ols-作為動差法mm)
9. [β̂₁ 的不偏性](#9-β̂₁-的不偏性)
10. [β̂₁ 的抽樣變異數](#10-β̂₁-的抽樣變異數)
11. [估計 σ² 與標準誤](#11-估計-σ²-與標準誤)
12. [SLR 與 MLR 的銜接預告](#12-slr-與-mlr-的銜接預告)

---

## 1. 簡單迴歸模型

### 核心定義

簡單線性迴歸模型（Simple Linear Regression Model, SLR）研究**單一自變數** $X$ 如何影響**應變數** $Y$。母體關係式寫為：

$$Y = \beta_0 + \beta_1 X + u$$

各組成成分的精確定義如下：

|    符號     | 統計名稱                                | 經濟/計量意涵                                  |
| :-------: | :---------------------------------- | :--------------------------------------- |
|    $Y$    | 應變數（Dependent Variable）             | 我們試圖解釋、預測或分析的經濟結果變數                      |
|    $X$    | 自變數（Independent Variable）           | 用來解釋 $Y$ 變動的單一核心變數                       |
| $\beta_0$ | 截距參數（Intercept Parameter）           | 當自變數 $X = 0$ 時，$Y$ 的基準水準（Baseline level） |
| $\beta_1$ | 斜率參數（Slope Parameter）               | 當 $X$ 每增加 1 單位時，在其他條件不變下 $Y$ 的邊際變動量      |
|    $u$    | 誤差項 / 擾動項（Error Term / Disturbance） | 包含所有**未納入模型、未被控制**但實際影響 $Y$ 的因素總和        |

---

### Y 與 X 的跨領域術語對照表

在不同學科與應用情境中，$Y$ 與 $X$ 有多種稱呼方式：

| 應變數 $Y$ 的稱呼 | 自變數 $X$ 的稱呼 | 常見應用學門 |
|:---|:---|:---|
| **Dependent variable**（應變數） | **Independent variable**（自變數） | 統計學、計量經濟學經典 |
| **Explained variable**（被解釋變數） | **Explanatory variable**（解釋變數） | 經濟學、實證研究 |
| **Response variable**（反應變數） | **Control variable**（控制變數） | 實驗設計、生物醫學統計 |
| **Predicted variable**（被預測變數） | **Predictor variable**（預測變數） | 應用統計、預測模型 |
| **Regressand**（被迴歸變數） | **Regressor**（迴歸變數） | 進階計量經濟學 |
| **Outcome variable**（結果變數） | **Treatment / Policy variable**（處理/政策變數） | 因果推論、政策評估 |
| **Label / Target**（標籤/目標） | **Feature / Attribute**（特徵/屬性） | 機器學習、資料科學（ML/DS） |

---

### 參數解讀與「其他條件不變」（Ceteris Paribus）

若假設誤差項 $u$ 在 $X$ 變動時保持不變（即 $\Delta u = 0$），則對模型取變動量：

$$\Delta Y = \beta_1 \Delta X \iff \beta_1 = \frac{\Delta Y}{\Delta X} \quad (\text{when } \Delta u = 0)$$

這正是經濟學核心概念——**「其他條件不變（Ceteris Paribus）」下的邊際因果效應**。

### 直觀說明

> **把誤差項 $u$ 想成一個「黑盒子垃圾桶」**：  
> 現實世界中影響經濟決策的因素成千上萬。當我們寫下：  
> $$\text{wage} = \beta_0 + \beta_1\,\text{educ} + u$$  
> 我們只選出了「教育年數（$\text{educ}$）」作為自變數。那麼個人的天生智商、家庭背景、人脈資源、工作熱忱、外貌魅力、運氣……等所有其他未控制的因素，**全部被無情地掃進了誤差項 $u$ 之中**。  
> 
> 如果天生能力高的人剛好讀了比較多書，那麼高學歷者的薪水較高，究竟是因為「多讀書（$\beta_1$ 的效果）」還是因為「他本來就比較聰明（$u$ 較大）」？這正是計量經濟學要花整個學期解決的核心挑戰（內生性問題）。

---

## 2. OLS 估計量的推導

### 最佳化目標：最小化殘差平方和

給定一組隨機抽取的樣本資料 $\{(X_i, Y_i): i = 1, 2, \ldots, n\}$，我們要找出一條最佳擬合直線：

$$\hat{Y} = b_0 + b_1 X$$

使得每個樣本點的實際觀測值 $Y_i$ 與直線預測值 $b_0 + b_1 X_i$ 之間的垂直誤差平方總和最小。

定義**殘差平方和（Sum of Squared Residuals / Errors, SSE）**為目標函數：

$$\min_{b_0, b_1} SSE(b_0, b_1) = \sum_{i=1}^n \left(Y_i - b_0 - b_1 X_i\right)^2$$

目標求出解 $(\hat{\beta}_0, \hat{\beta}_1)$，使其滿足一階微積分條件（First-Order Conditions, F.O.C.）。

---

### 完整推導：對 $b_0$ 的一階條件

對 $b_0$ 取偏微分並令其為 0：

$$\frac{\partial SSE(b_0, b_1)}{\partial b_0} = \sum_{i=1}^n 2\left(Y_i - b_0 - b_1 X_i\right) \cdot (-1) = 0$$

兩邊同除以 $-2$：

$$\sum_{i=1}^n \left(Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i\right) = 0$$

兩邊同除以樣本數 $n$：

$$\frac{1}{n}\sum_{i=1}^n Y_i - \hat{\beta}_0 - \hat{\beta}_1\left(\frac{1}{n}\sum_{i=1}^n X_i\right) = 0$$

利用樣本平均數定義 $\bar{Y} = \frac{1}{n}\sum Y_i$ 與 $\bar{X} = \frac{1}{n}\sum X_i$，得到至關重要的基本方程式：

$$\bar{Y} = \hat{\beta}_0 + \hat{\beta}_1 \bar{X} \quad (*)$$

移項即得**截距項估計量 $\hat{\beta}_0$** 的封閉形式解：

$$\hat{\beta}_0 = \bar{Y} - \hat{\beta}_1 \bar{X}$$

> **步驟說明**：這告訴我們，只要我們解出了斜率 $\hat{\beta}_1$，截距項 $\hat{\beta}_0$ 就完全被樣本平均點 $(\bar{X}, \bar{Y})$ 鎖定。

---

### 完整推導：對 $b_1$ 的一階條件

對 $b_1$ 取偏微分並令其為 0：

$$\frac{\partial SSE(b_0, b_1)}{\partial b_1} = \sum_{i=1}^n 2\left(Y_i - b_0 - b_1 X_i\right) \cdot (-X_i) = 0$$

兩邊同除以 $-2$：

$$\sum_{i=1}^n X_i \left(Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i\right) = 0 \quad (2)$$

將剛才推導出的 $\hat{\beta}_0 = \bar{Y} - \hat{\beta}_1 \bar{X}$ 代入式 $(2)$：

$$\sum_{i=1}^n X_i \left[ Y_i - (\bar{Y} - \hat{\beta}_1 \bar{X}) - \hat{\beta}_1 X_i \right] = 0$$

將括號內重新分組為離均差（deviations from mean）：

$$\sum_{i=1}^n X_i \left[ (Y_i - \bar{Y}) - \hat{\beta}_1 (X_i - \bar{X}) \right] = 0$$

拆開求和號：

$$\sum_{i=1}^n X_i (Y_i - \bar{Y}) - \hat{\beta}_1 \sum_{i=1}^n X_i (X_i - \bar{X}) = 0$$

移項：

$$\hat{\beta}_1 \sum_{i=1}^n X_i (X_i - \bar{X}) = \sum_{i=1}^n X_i (Y_i - \bar{Y})$$

---

#### 核心代數引理（Algebraic Lemmas）

為了將公式化為最簡潔的離均差對稱形式，我們證明以下兩個常用恆等式：

**引理 1**：離均差總和必為零  
$$\sum_{i=1}^n (X_i - \bar{X}) = \sum_{i=1}^n X_i - n\bar{X} = n\bar{X} - n\bar{X} = 0$$

**引理 2**：乘上常數 $\bar{X}$ 後加總為零  
$$\sum_{i=1}^n \bar{X}(X_i - \bar{X}) = \bar{X} \sum_{i=1}^n (X_i - \bar{X}) = \bar{X} \cdot 0 = 0$$

同理可得：
$$\sum_{i=1}^n \bar{X}(Y_i - \bar{Y}) = \bar{X} \sum_{i=1}^n (Y_i - \bar{Y}) = 0$$
$$\sum_{i=1}^n \bar{Y}(X_i - \bar{X}) = \bar{Y} \sum_{i=1}^n (X_i - \bar{X}) = 0$$

利用這些引理，我們可以自由地在求和式中加上或減去零項：

1. **分母轉換**：
   $$\sum_{i=1}^n X_i (X_i - \bar{X}) = \sum_{i=1}^n X_i (X_i - \bar{X}) - \sum_{i=1}^n \bar{X}(X_i - \bar{X}) = \sum_{i=1}^n (X_i - \bar{X})(X_i - \bar{X}) = \sum_{i=1}^n (X_i - \bar{X})^2$$

2. **分子轉換**：
   $$\sum_{i=1}^n X_i (Y_i - \bar{Y}) = \sum_{i=1}^n X_i (Y_i - \bar{Y}) - \sum_{i=1}^n \bar{X}(Y_i - \bar{Y}) = \sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y})$$
   亦可等價寫為：
   $$\sum_{i=1}^n (X_i - \bar{X})Y_i = \sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y}) + \bar{Y}\sum_{i=1}^n (X_i - \bar{X}) = \sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y})$$

---

### OLS 斜率估計量 $\hat{\beta}_1$ 的最終公式

將引理結論代回，得到**簡單線性迴歸斜率估計量（SLR Slope Estimator）**：

$$\hat{\beta}_1 = \frac{\sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y})}{\sum_{i=1}^n (X_i - \bar{X})^2} = \frac{\sum_{i=1}^n (X_i - \bar{X})Y_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

若分子分母同除以 $n - 1$，即可看出其統計統計本質：

$$\hat{\beta}_1 = \frac{\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})(Y_i - \bar{Y})}{\frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})^2} = \frac{\widehat{\text{Cov}}(X, Y)}{\widehat{\text{Var}}(X)}$$

### 直觀說明

> **在所有可能穿過資料點的無數條直線中，OLS 挑選了哪一條？**  
> OLS 挑選了那條讓「垂直預測誤差平方總和」達到全域最小的唯一直線。  
> 
> 從統計本質上看，斜率 $\hat{\beta}_1$ 就是**「樣本共變數」除以「自變數的樣本變異數」**。  
> 這意味著：$X$ 每跳動一個單位的變異量，平均會伴隨著多少單位的 $Y$ 同步共變。如果兩者正向聯動，斜率為正；反向聯動，斜率為負；若無線性聯動，斜率為零。

---

## 3. 配適值與殘差

### 基本公式定義

當我們透過 OLS 得到係數估計值 $\hat{\beta}_0$ 與 $\hat{\beta}_1$ 後，對任意樣本點 $i$：

1. **配適值（Fitted Value / Predicted Value）**：
   $$\hat{Y}_i = \hat{\beta}_0 + \hat{\beta}_1 X_i$$
   這是迴歸線對第 $i$ 筆觀測值 $Y_i$ 所給出的「最佳線性預測點」。

2. **殘差（Residual）**：
   $$\hat{u}_i = Y_i - \hat{Y}_i = Y_i - (\hat{\beta}_0 + \hat{\beta}_1 X_i)$$
   這是真實資料點與迴歸線上預測值之間的「垂直落差（Vertical distance）」。

---

### 重要概念區分：誤差項 $u_i$ vs 殘差 $\hat{u}_i$

這是初學者最常混淆的觀念之一。兩者在母體與樣本、理論與計算之間有著天壤之別：

| 比較維度 | 母體誤差項（Error Term）$u_i$ | 樣本殘差（Residual）$\hat{u}_i$ |
|:---|:---|:---|
| **數學定義** | $u_i = Y_i - \beta_0 - \beta_1 X_i$ | $\hat{u}_i = Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i$ |
| **參數屬性** | 來自母體真值 $\beta_0, \beta_1$ | 來自樣本估計值 $\hat{\beta}_0, \hat{\beta}_1$ |
| **可觀測性** | **永遠不可觀測（Unobservable）** | **可透過樣本數據精確算得（Observable）** |
| **本質屬性** | 母體隨機變數，代表真實自然法則中的雜訊 | 樣本計算值，是我們用 OLS 估計後的副產品 |
| **平均值性質** | 理論假設 $E[u_i] = 0$（假說，可能違背） | 代數必然 $\sum_{i=1}^n \hat{u}_i = 0$（由 FOC 保證恆成立） |
| **與 $X$ 的關係** | 理論外生性假設 $\text{Cov}(X, u) = 0$（可能不成立） | 樣本代數正交性 $\sum_{i=1}^n X_i \hat{u}_i = 0$（必恆成立） |
| **物理比喻** | 上帝視角下宇宙未知的總擾動 | 我們拿尺畫線後，點與尺之間的剩餘誤差 |

### 直觀說明

> **真實誤差 $u_i$ 是上帝的秘密，殘差 $\hat{u}_i$ 是人類手裡的估計偏差。**  
> 我們永遠不可能在現實世界中親眼看見 $u_i$；但只要把迴歸方程式算出來，電腦按下 Enter，螢幕上每一個點扣掉預測值得到的數字就是 $\hat{u}_i$。  
> 殘差 $\hat{u}_i$ 可以視為我們對未觀測誤差 $u_i$ 的一個**樣本估計值**。

---

## 4. OLS 的代數性質

只要迴歸模型包含截距項 $\hat{\beta}_0$，由一階微分條件（FOC）可自動導出 5 條純數學上的**代數恆等性質（Algebraic Properties）**。  
注意：這些性質是「純代數操作」的結果，**不需要任何機率統計假設（如常態性、獨立性、同質變異等）即可恆成立**。

---

### 1. 殘差的樣本總和必等於零

$$\sum_{i=1}^n \hat{u}_i = 0 \iff \bar{\hat{u}} = \frac{1}{n}\sum_{i=1}^n \hat{u}_i = 0$$

- **推導來源**：直接來自對 $\hat{\beta}_0$ 的一階條件 FOC (1)：
  $$\sum_{i=1}^n (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i) = \sum_{i=1}^n \hat{u}_i = 0$$
- **直觀解釋**：OLS 迴歸線會精準地穿過整群數據的正中間，高估所產生的正殘差與低估所產生的負殘差，在數值上恰好正負抵消。

---

### 2. 自變數與殘差的樣本內積必等於零（正交性）

$$\sum_{i=1}^n X_i \hat{u}_i = 0 \iff \mathbf{x}'\mathbf{\hat{u}} = 0$$

- **推導來源**：直接來自對 $\hat{\beta}_1$ 的一階條件 FOC (2)：
  $$\sum_{i=1}^n X_i (Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i) = \sum_{i=1}^n X_i \hat{u}_i = 0$$
- **推論**：樣本共變數亦必為零：
  $$\widehat{\text{Cov}}(X, \hat{u}) = \frac{1}{n-1}\sum_{i=1}^n (X_i - \bar{X})\hat{u}_i = \frac{1}{n-1}\left(\sum X_i \hat{u}_i - \bar{X}\sum \hat{u}_i\right) = 0$$
- **直觀解釋**：OLS 把自變數 $X$ 身上所有能用來預測 $Y$ 的線性資訊已經「徹底榨乾」；剩下的殘差 $\hat{u}$ 中，絕對找不到任何與 $X$ 相關的線性蛛絲馬跡。

---

### 3. 真實 $Y$ 的樣本總和必等於配適值 $\hat{Y}$ 的樣本總和

$$\sum_{i=1}^n Y_i = \sum_{i=1}^n \hat{Y}_i \iff \bar{Y} = \bar{\hat{Y}}$$

- **推導來源**：由定義 $Y_i = \hat{Y}_i + \hat{u}_i$，對兩邊取加總：
  $$\sum_{i=1}^n Y_i = \sum_{i=1}^n \hat{Y}_i + \sum_{i=1}^n \hat{u}_i = \sum_{i=1}^n \hat{Y}_i + 0 = \sum_{i=1}^n \hat{Y}_i$$
- **直觀解釋**：模型對全體樣本預測的總量水準，與全體真實觀測值的總量水準完全吻合，沒有系統性的多估或少估。

---

### 4. 配適值與殘差的樣本內積必等於零

$$\sum_{i=1}^n \hat{Y}_i \hat{u}_i = 0$$

- **推導來源**：利用 $\hat{Y}_i = \hat{\beta}_0 + \hat{\beta}_1 X_i$ 展開：
  $$\sum_{i=1}^n \hat{Y}_i \hat{u}_i = \sum_{i=1}^n (\hat{\beta}_0 + \hat{\beta}_1 X_i)\hat{u}_i = \hat{\beta}_0 \sum_{i=1}^n \hat{u}_i + \hat{\beta}_1 \sum_{i=1}^n X_i \hat{u}_i = \hat{\beta}_0(0) + \hat{\beta}_1(0) = 0$$
- **直觀解釋**：模型預測出的值（$\hat{Y}$）與預測失誤（$\hat{u}$）沒有任何線性關聯。預測值高的點，誤差不會傾向比較大或比較小。

---

### 5. 樣本平均數座標點 $(\bar{X}, \bar{Y})$ 必落在迴歸線上

$$\bar{Y} = \hat{\beta}_0 + \hat{\beta}_1 \bar{X}$$

- **推導來源**：即推導截距項時的關鍵式 $(*)$。
- **直觀解釋**：迴歸線就像一個蹺蹺板，不論資料點在周圍如何分散晃動，蹺蹺板的支點永遠被「釘死」在所有資料的幾何重心 $(\bar{X}, \bar{Y})$ 上。

---

> ⚠️ **重要例外警示**：  
> 以上性質 1、3、4、5 **完全依賴於模型有納入截距項 $\hat{\beta}_0$**。  
> 若使用者強行估計無截距迴歸模型（Regression through origin: $Y = \beta_1 X + u$），則 $\sum \hat{u}_i \ne 0$、$\bar{Y} \ne \bar{\hat{Y}}$，甚至可能算出負的 $R^2$。

---

## 5. 配適度 $R^2$

### 總變異分解（SST = SSE + SSR）

我們如何衡量迴歸直線對樣本數據的解釋能力好壞？計量經濟學將應變數的**總樣本變異**進行正交拆解。

定義以下三種平方和：

| 平方和名稱                               |   簡稱    | 完整數學定義式                                | 意涵                   |
| :---------------------------------- | :-----: | :------------------------------------- | :------------------- |
| **Total Sum of Squares**（總平方和）      | **SST** | $\sum_{i=1}^n (Y_i - \bar{Y})^2$       | 數據本身的總離散程度（以平均值為基準）  |
| **Explained Sum of Squares**（解釋平方和） | **SSE** | $\sum_{i=1}^n (\hat{Y}_i - \bar{Y})^2$ | 能夠被 $X$ 的變動所解釋的模型變異量 |
| **Residual Sum of Squares**（殘差平方和）  | **SSR** | $\sum_{i=1}^n \hat{u}_i^2$             | 模型無法解釋、留存在殘差中的未知變異量  |

> 📌 **術語記號防雷提示**：  
> 本筆記與 Wooldridge 教材一致採用：$SSE$ 代表 Explained，而 $SSR$ 代表 Residual。  
> 部分統計軟體或非計量教科書會將兩者簡稱顛倒（把殘差平方和稱為 SSE = Sum of Squared Errors，將解釋平方和稱為 SSR = Regression Sum of Squares）。閱讀文獻時請務必以「定義式」為準。

---

#### 完整推導：平方和恆等式

從真實值與平均值的離均差出發，技巧性地插入配適值 $\hat{Y}_i$：

$$Y_i - \bar{Y} = (Y_i - \hat{Y}_i) + (\hat{Y}_i - \bar{Y}) = \hat{u}_i + (\hat{Y}_i - \bar{Y})$$

兩邊取平方並對全體樣本加總：

$$\sum_{i=1}^n (Y_i - \bar{Y})^2 = \sum_{i=1}^n \left[ (\hat{Y}_i - \bar{Y}) + \hat{u}_i \right]^2$$

展開右邊的平方項：

$$\sum_{i=1}^n (Y_i - \bar{Y})^2 = \sum_{i=1}^n (\hat{Y}_i - \bar{Y})^2 + \sum_{i=1}^n \hat{u}_i^2 + 2\sum_{i=1}^n (\hat{Y}_i - \bar{Y})\hat{u}_i$$

檢視交叉項（Cross-product term）：

$$\sum_{i=1}^n (\hat{Y}_i - \bar{Y})\hat{u}_i = \sum_{i=1}^n \hat{Y}_i \hat{u}_i - \bar{Y}\sum_{i=1}^n \hat{u}_i$$

根據 OLS 的代數性質 4（$\sum \hat{Y}_i \hat{u}_i = 0$）與性質 1（$\sum \hat{u}_i = 0$）：

$$\sum_{i=1}^n (\hat{Y}_i - \bar{Y})\hat{u}_i = 0 - \bar{Y} \cdot 0 = 0$$

交叉項完美消失為 0！因此證得平方和可加性定理：

$$SST = SSE + SSR$$

$$\underbrace{\sum_{i=1}^n (Y_i - \bar{Y})^2}_{SST} = \underbrace{\sum_{i=1}^n (\hat{Y}_i - \bar{Y})^2}_{SSE} + \underbrace{\sum_{i=1}^n \hat{u}_i^2}_{SSR}$$

---

### 判定係數（Coefficient of Determination）$R^2$

將總變異等式兩邊同除以 $SST$：

$$1 = \frac{SSE}{SST} + \frac{SSR}{SST}$$

定義判定係數 $R^2$ 為：

$$R^2 \equiv \frac{SSE}{SST} = 1 - \frac{SSR}{SST}$$

因 $SSE \ge 0$ 且 $SSR \ge 0$，在有截距項的模型下必定滿足：

$$0 \le R^2 \le 1$$

- **統計與經濟解釋**：$100 \times R^2$ 代表應變數 $Y$ 的樣本變異中，**有百分之多少可以被自變數 $X$ 所線性解釋**。
- **與相關係數的關係**：在簡單線性迴歸中，$R^2$ 恰好等於樣本相關係數 $r_{XY}$ 的平方：
  $$R^2 = (r_{XY})^2$$

---

### 實證範例：CEO 薪資與股東權益報酬率

講義中引用的經典實證模型（資料集包含 209 家企業 CEO）：

$$\widehat{\text{salary}} = 963.191 + 18.501\,\text{roe}, \quad n = 209, \quad R^2 = 0.0132$$

- **解讀**：  
  企業的股東權益報酬率（$\text{roe}$）**僅僅解釋了 CEO 薪資變異的 1.32%**。  
  剩下高達 98.68% 的薪資變異是由未包含在模型中的其他因素（公司資產規模、產業類型、CEO 任期年資、股票選擇權結構等）所決定。

---

### ⚠️ 重要觀念澄清：低 $R^2$ 不代表模型無用！

在社科與微觀計量經濟學中，剛接觸迴歸的人常過度迷信高 $R^2$。請牢記以下準則：

1. **微觀橫斷面資料本質上充滿個體差異**：在研究個人薪資、家庭消費、企業投資時，$R^2$ 落在 $0.05 \sim 0.20$ 之間是家常便飯。
2. **高 $R^2$ 不等於估計量不偏（Unbiasedness）**：哪怕 $R^2 = 0.99$，若模型遺漏關鍵變數導致 $\text{Cov}(X, u) \ne 0$，斜率估計值依然是徹底扭曲的垃圾。
3. **高 $R^2$ 不等於因果關係（Causality）**：公雞叫聲與太陽升起的相關係數極高，迴歸 $R^2$ 接近 1，但公雞絕不可能導致日出。
4. **計量經濟學的核心追求是「因果效應 $\beta_1$ 的無偏估計」**，而不是為了虛榮的配適度去盲目追求高 $R^2$。

---

## 6. 非線性模型規格

### 「線性」的真正意義

> ⚠️ **計量核心原則**：  
> 「線性迴歸模型」中的「線性」，是指**對參數（$\beta_0, \beta_1$）為線性**，而**不是指對變數（$X, Y$）為線性**！

只要方程式可以寫成參數相乘相加的一階形式，變數本身無論是取自然對數 $\ln(\cdot)$、開平方根、取倒數還是取多項式，都屬於廣義的線性迴歸範疇。

---

### 四大對數轉換模型規格對照表

透過對應變數、自變數或兩者同時取自然對數 $\ln(\cdot)$，計量經濟學家能優雅地估計彈性（Elasticity）與半彈性（Semi-elasticity）：

| 模型規格名稱 | 迴歸方程式型態 | 自變數變動 ($\Delta X$) | 應變數變動 ($\Delta Y$) | $\beta_1$ 的精確解讀 | 經濟學範例 |
|:---|:---|:---:|:---:|:---|:---|
| **Level-Level**<br>（水準—水準） | $Y = \beta_0 + \beta_1 X + u$ | $\Delta X = 1$ 單位 | $\Delta Y = \beta_1$ 單位 | $X$ 每增加 1 單位，$Y$ 平均增加 $\beta_1$ 個單位 | 考試成績 vs 學習時數<br>$\Delta\text{Score} = \beta_1 \Delta\text{Hours}$ |
| **Level-Log**<br>（水準—對數） | $Y = \beta_0 + \beta_1 \ln(X) + u$ | $\%\Delta X = 1\%$ | $\Delta Y = \frac{\beta_1}{100}$ 單位 | $X$ 每增加 1%，$Y$ 平均增加 $(\beta_1 / 100)$ 個單位 | 嬰兒出生體重 vs 家庭收入<br>$\text{bwght} = \beta_0 + \beta_1\ln(\text{faminc})$ |
| **Log-Level**<br>（對數—水準） | $\ln(Y) = \beta_0 + \beta_1 X + u$ | $\Delta X = 1$ 單位 | $\%\Delta Y = (100\beta_1)\%$ | $X$ 每增加 1 單位，$Y$ 平均增加 $(100\beta_1)\%$（成長率/半彈性） | 明瑟工資方程式（Mincer）<br>$\ln(\text{wage}) = \beta_0 + \beta_1\,\text{educ}$ |
| **Log-Log**<br>（對數—對數） | $\ln(Y) = \beta_0 + \beta_1 \ln(X) + u$ | $\%\Delta X = 1\%$ | $\%\Delta Y = \beta_1\%$ | $X$ 每增加 1%，$Y$ 平均增加 $\beta_1\%$（**恆常彈性 Constant Elasticity**） | 需求價格彈性、CEO 薪資對銷貨額<br>$\ln(\text{salary}) = \beta_0 + \beta_1\ln(\text{sales})$ |

---

### 微積分數學推導依據

利用微分近似公式：當 $\Delta z$ 很小時，$\Delta \ln(z) \approx \frac{\Delta z}{z} = \frac{\%\Delta z}{100}$。

1. **以 Log-Level 為例**：
   $$\ln(Y) = \beta_0 + \beta_1 X \implies \frac{d\ln(Y)}{dX} = \beta_1 \iff \frac{dY / Y}{dX} = \beta_1 \implies \frac{\Delta Y}{Y} \approx \beta_1 \Delta X$$
   乘上 100 後即得百分比變化：$\%\Delta Y \approx (100 \beta_1) \Delta X$。

2. **以 Log-Log 為例**：
   $$\ln(Y) = \beta_0 + \beta_1 \ln(X) \implies \frac{d\ln(Y)}{d\ln(X)} = \frac{dY / Y}{dX / X} = \beta_1$$
   這正是經濟學中**彈性（Elasticity）**的定義：$\beta_1 = \frac{\%\Delta Y}{\%\Delta X}$。

### 直觀說明

> **為什麼經濟學家這麼熱愛取 Log？**  
> 1. **消除量綱影響**：百分比無尺度限制，可以直接跨國、跨貨幣比較。  
> 2. **收斂極端值**：像收入、房價、公司資產這類高度右偏（Right-skewed）的數據，取自然對數後會轉變成近似對稱的鐘形常態分配。  
> 3. **直接詮釋彈性**：Log-Log 模型的斜率就是現成的需求彈性或規模報酬，符合經濟理論直覺。

---

## 7. SLR 假設計量框架（SLR.1–SLR.5）

為了探討 OLS 估計量在重複抽樣下的統計性質（例如：它究竟是不是真值的無偏估計？它的抽樣變異數有多大？），我們必須建立嚴謹的機率母體假設。

這五條假設合稱為**簡單線性迴歸的高斯—馬可夫假設（Gauss-Markov Assumptions for SLR）**。

---

### SLR.1：參數線性（Linear in Parameters）

在母體模型中，應變數 $Y$ 與自變數 $X$ 及未觀測誤差項 $u$ 的關係對參數 $\beta_0, \beta_1$ 為線性：

$$Y = \beta_0 + \beta_1 X + u$$

我們定義母體誤差項的無條件平均值為零：$E[u] = 0$（若 $E[u] = \alpha \ne 0$，只要將截距定義為 $\beta_0^* = \beta_0 + \alpha$，即可重新使新誤差期望值歸零）。

---

### SLR.2：隨機抽樣（Random Sampling）

我們擁有一組大小為 $n$ 的隨機樣本 $\{(X_i, Y_i): i = 1, 2, \ldots, n\}$，其產生過程為**獨立且同分配（i.i.d.）**，每一組觀測值皆遵循母體模型：

$$Y_i = \beta_0 + \beta_1 X_i + u_i, \quad i = 1, 2, \ldots, n$$

---

### SLR.3：自變數存在樣本變異（Sample Variation in Explanatory Variable）

在給定的樣本中，自變數 $X_i$ 不能全部取同一個固定常數：

$$SST_X = \sum_{i=1}^n (X_i - \bar{X})^2 > 0$$

- **直觀理由**：回顧斜率估計量 $\hat{\beta}_1$ 的分母就是 $\sum (X_i - \bar{X})^2$。若所有人教育年數都是 16 年（全無變異），在坐標圖上所有點落在同一條垂直線上，我們根本無法畫出一條斜率唯一的直線。

---

### SLR.4：零條件均值（Zero Conditional Mean）——關鍵核心假設！

給定自變數 $X$ 的任何取值，誤差項 $u$ 的期望值恆等於 0：

$$E[u \mid X] = 0$$

這是整個計量經濟學最關鍵、最核心、也最容易被違背的假設！

#### 重要數學推論

1. **均值獨立必定推導出零共變數（外生性 Exogeneity）**：
   $$E[Xu] = E_X\left[X \cdot E[u|X]\right] = E_X[X \cdot 0] = 0$$
   $$\text{Cov}(X, u) = E[Xu] - E[X]E[u] = 0 - 0 = 0$$
   也就是說，$X$ 與誤差項 $u$ 在母體中毫無線性關聯。

2. **母體迴歸函數（PRF）即為條件期望函數（CEF）**：
   $$E[Y \mid X] = E[\beta_0 + \beta_1 X + u \mid X] = \beta_0 + \beta_1 X + E[u \mid X] = \beta_0 + \beta_1 X$$
   這說明：OLS 試圖估計的直線，本質上就是「給定 $X$ 時，$Y$ 的真實條件平均值軌跡」。

#### SLR.4 何時會被打破？實例分析

- **案例 1：大學成績與出席率**  
  $$\text{grade} = \beta_0 + \beta_1\,\text{Attend} + u$$  
  誤差項 $u$ 包含學生的「天賦智力」與「學習自律性」。自律且聰明的學生出席率通常極高（$\text{Attend} = 32$），懶惰的學生出席率低（$\text{Attend} = 10$）。  
  這導致：$E[u \mid \text{Attend} = 32] > E[u \mid \text{Attend} = 10] \ne 0$！  
  **後果**：SLR.4 破功，$X$ 具有內生性，OLS 算出來的 $\hat{\beta}_1$ 會嚴重高估出席率的真實提分效果（包含了自律與聰明的加成）。

- **案例 2：薪資與教育年數**  
  $$\text{wage} = \beta_0 + \beta_1\,\text{educ} + u$$  
  誤差項 $u$ 包含個人的「未觀測工作能力（Ability）」。天生能力強的人更有意願與能力讀完大學碩士（$\text{educ} = 16$），導致 $E[u \mid \text{educ} = 16] > E[u \mid \text{educ} = 12]$。  
  **後果**：教育報酬率被高估，這就是著名的「能力偏誤（Ability Bias）」。

---

### SLR.5：同質變異性（Homoskedasticity）

給定自變數 $X$ 的任何取值，誤差項 $u$ 的條件變異數為一固定常數 $\sigma^2$：

$$\text{Var}(u \mid X) = \sigma^2$$

利用條件變異數定義，這等價於：

$$\text{Var}(Y \mid X) = \sigma^2$$

- **同質變異（Homoskedasticity）**：不論 $X$ 取 10 還是 100，誤差散布的胖瘦寬窄完全相同。
- **異質變異（Heteroskedasticity）**：$\text{Var}(u \mid X)$ 會隨 $X$ 的大小而改變。

#### 實例：工資方程式中的異質變異

$$\text{wage} = \beta_0 + \beta_1\,\text{educ} + u$$

在低學歷族群（$\text{educ} = 9$），多數人從事受最低工資法保護的非技術性基層勞動，薪資變異極小；  
但在高學歷族群（$\text{educ} = 18$），有人成為跨國企業高階主管或創業家年薪千萬，也有人從事文教非營利組織領普通薪水，薪水上下落差極為懸殊！  
因此：$\text{Var}(\text{wage} \mid \text{educ})$ 隨著教育年數增加而急遽放大。

> ⚠️ **關鍵提問：異質變異會破壞 OLS 的不偏性嗎？**  
> **答案是：絕對不會！**  
> 證明無偏性只需要 SLR.1 至 SLR.4。只要 SLR.4 成立，即使有嚴重的異質變異，OLS 斜率估計值依然是不偏的！  
> 但異質變異會導致傳統的「變異數公式」與「標準誤」失真，進而使 t 檢定與信賴區間產生錯誤結論。

---

## 8. OLS 作為動差法（MM）

在統計學中，**動差法（Method of Moments, MM）**是一種經典的參數估計哲學：**用「樣本動差」去模擬並替代「母體理論動差」，藉此反解未知參數**。

在簡單線性迴歸中，OLS 與動差法呈現了令人讚嘆的數學等價性。

---

### 1. 建立母體動差條件

根據關鍵假設 SLR.4（$E[u \mid X] = 0$），我們可以立刻寫出兩個母體動差恆等式：

1. **一階動差條件**：
   $$E[u] = 0 \iff E[Y - \beta_0 - \beta_1 X] = 0$$

2. **交叉動差條件**（外生性條件）：
   $$E[Xu] = 0 \iff E[X(Y - \beta_0 - \beta_1 X)] = 0$$

這兩個母體動差條件是由母體機率結構所賦予的真實特性。

---

### 2. 轉換為對應的樣本動差條件

動差法的核心思維：用樣本平均數 $\frac{1}{n}\sum_{i=1}^n (\cdot)$ 來估計母體期望值 $E[\cdot]$。  
將母體參數 $(\beta_0, \beta_1)$ 替換為樣本估計值 $(\hat{\beta}_0, \hat{\beta}_1)$，令樣本動差強制等於 0：

1. **樣本動差條件 1**：
   $$\frac{1}{n}\sum_{i=1}^n \left(Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i\right) = 0 \iff \sum_{i=1}^n \hat{u}_i = 0$$

2. **樣本動差條件 2**：
   $$\frac{1}{n}\sum_{i=1}^n X_i\left(Y_i - \hat{\beta}_0 - \hat{\beta}_1 X_i\right) = 0 \iff \sum_{i=1}^n X_i \hat{u}_i = 0$$

---

### 3. 完美殊途同歸

請回頭檢視本文第 2 節 OLS 一階微分條件（FOC）中的式 (1) 與式 (2)：  
**動差法所列出的兩個聯立方程式，與 OLS 最小化殘差平方和求導出的條件完全一模一樣！**

### 直觀說明

> **兩種完全不同的視角，走向了完全相同的終點：**  
> - **OLS（幾何視角）**：在歐氏空間中，尋找一條距離樣本點垂直平方距離最小的幾何直線。  
> - **MM（統計機率視角）**：尋找一組參數，強制使樣本誤差滿足母體所具備的外生性動差條件。  
> 
> 這不是巧合，而是簡單線性迴歸在數學架構上的高度和諧。

---

## 9. β̂₁ 的不偏性

### 定義

估計量 $\hat{\beta}_1$ 是母體真值 $\beta_1$ 的**不偏估計量（Unbiased Estimator）**，若且唯若：

$$E[\hat{\beta}_1] = \beta_1$$

這代表在無數次平行的抽樣試驗中，我們每次算出的 $\hat{\beta}_1$ 或許有些偏大、有些偏小，但所有可能估計值的**平均期望值精確命中真實母體參數**。

---

### 完整推導步驟

此推導僅需使用高斯—馬可夫假設 **SLR.1 至 SLR.4**。

#### 步驟 1：代入母體模型

由第 2 節結論，斜率估計量可寫為：

$$\hat{\beta}_1 = \frac{\sum_{i=1}^n (X_i - \bar{X})Y_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

根據 SLR.1，將母體真實數據生成過程（DGP）$Y_i = \beta_0 + \beta_1 X_i + u_i$ 代入分子：

$$\hat{\beta}_1 = \frac{\sum_{i=1}^n (X_i - \bar{X})\left(\beta_0 + \beta_1 X_i + u_i\right)}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

---

#### 步驟 2：展開分子並化簡

將分子拆為三項之和：

$$\sum_{i=1}^n (X_i - \bar{X})\left(\beta_0 + \beta_1 X_i + u_i\right) = \beta_0 \sum_{i=1}^n (X_i - \bar{X}) + \beta_1 \sum_{i=1}^n (X_i - \bar{X})X_i + \sum_{i=1}^n (X_i - \bar{X})u_i$$

利用先前證過的代數引理逐項化簡：
1. 第一項：$\beta_0 \sum (X_i - \bar{X}) = \beta_0 \cdot 0 = 0$
2. 第二項：$\beta_1 \sum (X_i - \bar{X})X_i = \beta_1 \sum (X_i - \bar{X})^2$

因此分子簡化為：

$$\beta_1 \sum_{i=1}^n (X_i - \bar{X})^2 + \sum_{i=1}^n (X_i - \bar{X})u_i$$

將分子放回分母，分開相除：

$$\hat{\beta}_1 = \frac{\beta_1 \sum_{i=1}^n (X_i - \bar{X})^2}{\sum_{i=1}^n (X_i - \bar{X})^2} + \frac{\sum_{i=1}^n (X_i - \bar{X})u_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

得到**估計量分解核心恆等式**：

$$\hat{\beta}_1 = \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X})u_i}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

> 💡 **結構剖析**：  
> 估計量 = $\underbrace{\beta_1}_{\text{真實參數}} + \underbrace{\frac{\sum (X_i - \bar{X})u_i}{\sum (X_i - \bar{X})^2}}_{\text{由抽樣誤差 } u_i \text{ 引起的雜訊}}$。

---

#### 步驟 3：取條件期望值

固定所有樣本自變數集合 $\mathbf{X} \equiv \{X_1, X_2, \ldots, X_n\}$，對 $\hat{\beta}_1$ 取條件期望值：

$$E[\hat{\beta}_1 \mid \mathbf{X}] = E\left[ \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X})u_i}{\sum_{i=1}^n (X_i - \bar{X})^2} \;\middle|\; \mathbf{X} \right]$$

在給定 $\mathbf{X}$ 的條件下，$\beta_1$ 與所有含有 $X_i, \bar{X}$ 的項都視為已知確定常數，期望值可以直接穿透進去作用在隨機變數 $u_i$ 上：

$$E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X}) E[u_i \mid \mathbf{X}]}{\sum_{i=1}^n (X_i - \bar{X})^2}$$

根據 SLR.2（隨機抽樣，觀測值彼此獨立）與 **SLR.4（零條件均值 $E[u_i \mid X_i] = 0$）**：

$$E[u_i \mid \mathbf{X}] = E[u_i \mid X_i] = 0, \quad \forall i$$

代入後分子整項歸零：

$$E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X}) \cdot 0}{\sum_{i=1}^n (X_i - \bar{X})^2} = \beta_1 + 0 = \beta_1$$

---

#### 步驟 4：套用重複期望定律（LIE）

利用機率論中的重複期望定律（Law of Iterated Expectations, LIE，見 Unit 2 筆記）：

$$E[\hat{\beta}_1] = E_{\mathbf{X}}\left[ E[\hat{\beta}_1 \mid \mathbf{X}] \right] = E_{\mathbf{X}}[\beta_1] = \beta_1 \quad \checkmark$$

推導完畢！證得 $\hat{\beta}_1$ 是 $\beta_1$ 的不偏估計量。

---

### 補充推導：截距項 $\hat{\beta}_0$ 的不偏性

同樣在 SLR.1–SLR.4 下，截距項估計量亦為不偏：

$$\hat{\beta}_0 = \bar{Y} - \hat{\beta}_1 \bar{X} = (\beta_0 + \beta_1 \bar{X} + \bar{u}) - \hat{\beta}_1 \bar{X} = \beta_0 + (\beta_1 - \hat{\beta}_1)\bar{X} + \bar{u}$$

給定 $\mathbf{X}$ 取條件期望值：

$$E[\hat{\beta}_0 \mid \mathbf{X}] = \beta_0 + (\beta_1 - E[\hat{\beta}_1 \mid \mathbf{X}])\bar{X} + E[\bar{u} \mid \mathbf{X}]$$

因 $E[\hat{\beta}_1 \mid \mathbf{X}] = \beta_1$ 且 $E[\bar{u} \mid \mathbf{X}] = 0$：

$$E[\hat{\beta}_0 \mid \mathbf{X}] = \beta_0 + (\beta_1 - \beta_1)\bar{X} + 0 = \beta_0 \implies E[\hat{\beta}_0] = \beta_0 \quad \checkmark$$

### 直觀說明

> **不偏性像是一個「沒有系統性偏差的打靶槍手」**：  
> 我們手上的一份樣本算出來的 $\hat{\beta}_1$ 幾乎不可能剛好等於上帝設定的真值 $\beta_1$。但是「不偏性」保證了：這把槍既不會習慣性往左偏、也不會習慣性往右偏。只要重複做一萬次實驗，這一萬個估計值的平均值一定會精準打中靶心。

---

## 10. β̂₁ 的抽樣變異數

不偏性保證了估計量的「中心位置」正確，但如果估計量在靶心周圍劇烈晃動（變異數巨大），單次估計的結果依然極不可靠。  
因此我們必須推導 $\hat{\beta}_1$ 的**抽樣變異數（Sampling Variance）**。

---

### 完整推導步驟

此推導必須在 **SLR.1 至 SLR.5** 全部滿足的環境下進行。

定義權重常數係數：

$$w_i \equiv \frac{X_i - \bar{X}}{\sum_{j=1}^n (X_j - \bar{X})^2} = \frac{X_i - \bar{X}}{SST_X}$$

檢驗權重 $w_i$ 的代數性質：
1. $\sum_{i=1}^n w_i = \frac{\sum(X_i - \bar{X})}{SST_X} = 0$
2. $\sum_{i=1}^n w_i^2 = \sum_{i=1}^n \left(\frac{X_i - \bar{X}}{SST_X}\right)^2 = \frac{\sum (X_i - \bar{X})^2}{(SST_X)^2} = \frac{SST_X}{(SST_X)^2} = \frac{1}{SST_X}$

將權重代入估計量分解式：

$$\hat{\beta}_1 = \beta_1 + \sum_{i=1}^n w_i u_i$$

在給定 $\mathbf{X}$ 的條件下，$w_i$ 與 $\beta_1$ 皆為固定常數，取條件變異數：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \text{Var}\left( \beta_1 + \sum_{i=1}^n w_i u_i \;\middle|\; \mathbf{X} \right) = \text{Var}\left( \sum_{i=1}^n w_i u_i \;\middle|\; \mathbf{X} \right)$$

根據 **SLR.2（隨機抽樣）**，樣本觀測值相互獨立，因此不同觀測值的誤差項之間共變數為零：

$$\text{Var}\left( \sum_{i=1}^n w_i u_i \;\middle|\; \mathbf{X} \right) = \sum_{i=1}^n w_i^2 \text{Var}(u_i \mid \mathbf{X})$$

再根據 **SLR.5（同質變異假設 $\text{Var}(u_i \mid \mathbf{X}) = \sigma^2$）**：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \sum_{i=1}^n w_i^2 \sigma^2 = \sigma^2 \sum_{i=1}^n w_i^2$$

將 $\sum w_i^2 = \frac{1}{SST_X}$ 代入，即得到舉世聞名的變異數公式：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{SST_X} = \frac{\sigma^2}{\sum_{i=1}^n (X_i - \bar{X})^2} \quad \checkmark$$

---

### 決定變異數大小的三大關鍵因素

檢視公式 $\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{\sum (X_i - \bar{X})^2}$，斜率估計量的精確度取決於三個要素：

| 影響因子 | 變動方向 | 對 $\text{Var}(\hat{\beta}_1)$ 的影響 | 直觀機制解釋 |
|:---|:---:|:---:|:---|
| **1. 母體誤差變異數 $\sigma^2$** | $\sigma^2 \uparrow$ | $\text{Var}(\hat{\beta}_1) \uparrow$ | 母體環境中的雜訊越多、不可控的外生干擾越大，樣本點越發散，估計直線斜率就越不穩定。 |
| **2. 自變數樣本總變異 $SST_X$** | $SST_X \uparrow$ | $\text{Var}(\hat{\beta}_1) \downarrow$ | $X$ 越分散、數據涵蓋的自變數範圍越寬廣，提供了更穩定的「槓桿支點」，能有效抑制上下晃動。 |
| **3. 樣本大小 $n$** | $n \uparrow$ | $\text{Var}(\hat{\beta}_1) \downarrow$ | 因為 $SST_X = \sum (X_i - \bar{X})^2 \approx (n-1)S_X^2$，樣本數增加會使分母大致呈 $n$ 倍線性膨脹，使變異數以 $O(1/n)$ 速度收斂至 0。 |

### 直觀說明

> **阿基米德的槓桿原理**：  
> 把估計直線想成一根槓桿。  
> 如果所有人的教育年數都擠在 12 到 13 年之間（$SST_X$ 極小，槓桿很短），只要有幾筆資料的薪水碰巧受極端雜訊影響，整根槓桿的傾斜角度就會被大幅扭轉！  
> 反之，如果資料涵蓋從小學畢業（6 年）到博士（22 年）的極寬廣範圍（$SST_X$ 巨大，槓桿極長），兩端堅實的數據點會把整條直線牢牢定死，估計出的斜率將極度精準。

---

## 11. 估計 σ² 與標準誤

在上一節的理論變異數公式 $\text{Var}(\hat{\beta}_1) = \frac{\sigma^2}{SST_X}$ 中，母體誤差變異數 $\sigma^2$ 是一個**未知的母體參數**。  
為了在實際資料中進行假設檢定與信賴區間建構，我們必須先從樣本中把 $\sigma^2$ 估計出來。

---

### 1. 誤差變異數的無偏估計量 $\hat{\sigma}^2$

母體誤差項 $u_i$ 不可觀測，但我們手頭上有其樣本對應物——殘差 $\hat{u}_i$。  
定義 $\sigma^2$ 的估計量為：

$$\hat{\sigma}^2 = \frac{1}{n-2}\sum_{i=1}^n \hat{u}_i^2 = \frac{SSR}{n-2}$$

其平方根 $\hat{\sigma} = \sqrt{\hat{\sigma}^2}$ 稱為**迴歸標準誤（Standard Error of Regression, SER）**。

---

### 2. 為什麼分母是 $n - 2$？（自由度的本質）

為什麼分母除以 $n - 2$ 而不是 $n$？

1. **自由度扣除原則**：  
   在最一開始，樣本中有 $n$ 個完全獨立隨機的觀測點（擁有 $n$ 個自由度）。  
   然而，殘差 $\hat{u}_i$ 必須被動服從 OLS 的兩個一階條件約束：
   - 限制 1：$\sum_{i=1}^n \hat{u}_i = 0$
   - 限制 2：$\sum_{i=1}^n X_i \hat{u}_i = 0$
   因為我們在計算殘差前，已經先利用這組樣本估計了 2 個母體未知參數（$\hat{\beta}_0$ 與 $\hat{\beta}_1$），這消耗了 2 個自由度。
2. **數學無偏性保證（Wooldridge 定理 2.3）**：  
   OLS 估計本質上就是刻意挑選參數讓 $\sum \hat{u}_i^2$ 最小化，因此殘差平方和在幾何上必然系統性小於真實誤差平方和 $\sum u_i^2$。  
   數學推導證明：$E[SSR \mid \mathbf{X}] = (n-2)\sigma^2$。  
   因此，唯有除以自由度 $n - 2$，才能精確校正這種低估傾向，確保估計量無偏：
   $$E[\hat{\sigma}^2] = \sigma^2$$

---

### 3. 斜率估計量的標準誤（Standard Error）

將未知參數 $\sigma$ 替換為其無偏估計值 $\hat{\sigma}$，得到 $\hat{\beta}_1$ 的估計變異數：

$$\widehat{\text{Var}}(\hat{\beta}_1) = \frac{\hat{\sigma}^2}{\sum_{i=1}^n (X_i - \bar{X})^2} = \frac{\hat{\sigma}^2}{SST_X}$$

取平方根，即得計量經濟學推論最重要的武器——**斜率標準誤（Standard Error of $\hat{\beta}_1$）**：

$$\text{se}(\hat{\beta}_1) = \frac{\hat{\sigma}}{\sqrt{SST_X}} = \frac{\hat{\sigma}}{\sqrt{\sum_{i=1}^n (X_i - \bar{X})^2}}$$

同理，截距項 $\hat{\beta}_0$ 的標準誤為：

$$\text{se}(\hat{\beta}_0) = \hat{\sigma}\sqrt{\frac{1}{n} + \frac{\bar{X}^2}{SST_X}} = \hat{\sigma}\sqrt{\frac{\sum_{i=1}^n X_i^2}{n \sum_{i=1}^n (X_i - \bar{X})^2}}$$

### 直觀說明

> **標準誤 $\text{se}(\hat{\beta}_1)$ 是一把「衡量估計不確定性」的尺**：  
> 當你向主管或教授報告「教育年數的斜率估計值是 0.08」時，這只是單點猜測。  
> 如果 $\text{se}(\hat{\beta}_1) = 0.005$，代表估計極為精準；如果 $\text{se}(\hat{\beta}_1) = 0.09$，代表這個 0.08 可能只是抽樣隨機產生的幻覺。  
> 後續所有的 $t$ 檢定（$t = \frac{\hat{\beta}_1 - 0}{\text{se}(\hat{\beta}_1)}$）與 95% 信賴區間（$[\hat{\beta}_1 \pm 1.96 \cdot \text{se}(\hat{\beta}_1)]$），都是以標準誤為骨幹搭建起來的。

> ⚠️ **異質變異警示**：上述標準誤公式在異質變異（SLR.5 破功）時**完全失效**！實務中若存在異質變異，必須使用 White 異質穩健標準誤（Robust Standard Errors）。

---

## 12. SLR 與 MLR 的銜接預告

### 簡單線性迴歸的致命弱點

簡單線性迴歸（SLR）在教學上無比優美，但在真實經濟學研究中，**幾乎沒有任何實證論文能單靠 SLR 站得住腳**。

根本原因在於：
1. 現實中任何經濟成果變數 $Y$，背後的驅動因素必定不只一個。
2. SLR 強行把所有其他因素通通丟進誤差項 $u$。
3. 一旦某個被遺漏的變數 $Z$ 同時與自變數 $X$ 有關聯，就會導致：
   $$\text{Cov}(X, u) \ne 0 \iff E[u \mid X] \ne 0$$
   這徹底粉碎了關鍵假設 **SLR.4**！
4. 結果就是惡名昭彰的**「遺漏變數偏誤（Omitted Variable Bias, OVB）」**，導致 OLS 估計量產生嚴重偏差，喪失所有因果推論價值。

---

### 多元線性迴歸（MLR）的救贖之路

為了解決遺漏變數問題，我們不能再把其他重要變數塞在黑盒子 $u$ 裡面，而是要把他們一尊一尊請進迴歸模型中：

$$Y = \beta_0 + \beta_1 X_1 + \beta_2 X_2 + \beta_3 X_3 + \cdots + \beta_k X_k + u$$

在多元線性迴歸（Multiple Linear Regression, MLR）的架構下：
- $\beta_1$ 代表**在控制住 $X_2, X_3, \ldots, X_k$ 保持不變的情況下**，$X_1$ 對 $Y$ 的淨效果（Partial effect / Net ceteris paribus effect）。
- 我們不再盲目依賴「上帝賜予的天然外生性」，而是靠計量科學家「主動控制干擾因素」，拯救條件均值為零的假設。

---

### 🗺️ Unit 4 到 Unit 5 的概念演進地圖

```
Unit 4: 簡單線性迴歸 (SLR)
│
├── 模型設定：Y = β₀ + β₁X + u
├── 估計方法：最小化殘差平方和 (SSE) → FOC 解出 (β̂₀, β̂₁)
├── 代數性質：Σû = 0, ΣXû = 0, Ȳ = β̂₀ + β̂₁X̄
├── 配適評估：SST = SSE + SSR → R² = 1 - SSR/SST
├── 統計推論：高斯—馬可夫假設 SLR.1–SLR.5
│    ├── SLR.4: E[u|X] = 0 → 無偏性 E[β̂₁] = β₁
│    └── SLR.5: Var(u|X) = σ² → Var(β̂₁) = σ²/SSTₓ
│
└── 致命瓶頸：遺漏變數導致 Cov(X, u) ≠ 0（內生性災難）
     │
     ▼
Unit 5: 多元線性迴歸 (MLR) 預告
     ├── 矩陣表示法：Y = Xβ + u
     ├── 偏迴歸與 Frisch-Waugh-Lovell (FWL) 定理
     ├── 遺漏變數偏誤公式 (OVB Formula)
     └── 多元共線性與變異數膨脹因子 (VIF)
```

---

## 總結複習速查表

| 主題          | 核心公式 / 結論                                                                                                                             | 關鍵意義 / 條件                                   |
| :---------- | :------------------------------------------------------------------------------------------------------------------------------------ | :------------------------------------------ |
| **SLR 模型**  | $Y = \beta_0 + \beta_1 X + u$                                                                                                         | 母體真實數據生成過程                                  |
| **OLS 斜率**  | $\hat{\beta}_1 = \frac{\sum (X_i - \bar{X})Y_i}{\sum (X_i - \bar{X})^2} = \frac{\widehat{\text{Cov}}(X, Y)}{\widehat{\text{Var}}(X)}$ | 最小化殘差平方和得出的閉合解                              |
| **OLS 截距**  | $\hat{\beta}_0 = \bar{Y} - \hat{\beta}_1 \bar{X}$                                                                                     | 保證迴歸線通過樣本均值點 $(\bar{X}, \bar{Y})$           |
| **正交性**     | $\sum \hat{u}_i = 0, \quad \sum X_i \hat{u}_i = 0$                                                                                    | 來自 FOC 的代數必然性質（需含截距）                        |
| **變異分解**    | $SST = SSE + SSR$                                                                                                                     | 交叉項正交為零，僅適用於含截距模型                           |
| **判定係數**    | $R^2 = \frac{SSE}{SST} = 1 - \frac{SSR}{SST} = (r_{XY})^2$                                                                            | 樣本內線性配適程度，高 $R^2 \ne$ 因果關係                  |
| **無偏性**     | $E[\hat{\beta}_1] = \beta_1$                                                                                                          | **需要假設 SLR.1–SLR.4**（核心為 $E[u \mid X] = 0$） |
| **抽樣變異數**   | $\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sigma^2}{SST_X}$                                                                  | **需要假設 SLR.1–SLR.5**（包含同質變異）                |
| **誤差變異數估計** | $\hat{\sigma}^2 = \frac{SSR}{n-2}$                                                                                                    | 自由度扣除 2，確保 $E[\hat{\sigma}^2] = \sigma^2$   |
| **標準誤**     | $\text{se}(\hat{\beta}_1) = \frac{\hat{\sigma}}{\sqrt{SST_X}}$                                                                        | 統計推論（t 檢定、信賴區間）的基準尺規                        |
