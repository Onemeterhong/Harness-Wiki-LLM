---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit10
aliases:
  - 定性資訊
  - 虛擬變數
  - Dummy Variables
  - 虛擬變數陷阱
  - Chow Test
  - 線性機率模型
  - LPM
up: "[[計量經濟學索引]]"
related: "[[Unit9_多元迴歸進階議題整理]]"
---

# Unit 10：定性資訊與虛擬變數（Qualitative Information & Dummy Variables）概念整理

> **來源**：Introductory Econometrics I — Unit 10: Multiple Regression Analysis with Qualitative Information  
> Instructor: Jen-Che Liao｜National Chengchi University｜December 16, 2026  
> 參考教材：Wooldridge Chapter 7

---

## 目錄

1. [虛擬變數基礎與分類（Dummy Variables & Types）](#1-虛擬變數基礎與分類dummy-variables--types)
2. [虛擬變數陷阱與截距／斜率差異](#2-虛擬變數陷阱與截距斜率差異)
3. [$\log(Y)$ 模型中虛擬變數係數的精確詮釋](#3-logy-模型中虛擬變數係數的精確詮釋)
4. [多類別虛擬變數與交互作用（Multiple Categories & Interactions）](#4-多類別虛擬變數與交互作用multiple-categories--interactions)
5. [納入順序資訊（Ordinal Information）](#5-納入順序資訊ordinal-information)
6. [跨群組迴歸檢定與 Chow Test](#6-跨群組迴歸檢定與-chow-test)
7. [虛擬應變數：線性機率模型（LPM）](#7-虛擬應變數線性機率模型lpm)
8. [總結核心架構圖](#8-總結核心架構圖)

---

## 1. 虛擬變數基礎與分類（Dummy Variables & Types）

在經濟學中，許多重要資訊並非連續數字（如所得、年齡），而是**定性或類別資訊（Qualitative / Categorical Information）**，例如性別、城鄉居住地、是否擁有電腦、是否參與勞動市場等。

### 1.1 二元變數（Binary Zero-One Variable）定義

為了將定性特徵放進數學迴歸模型，我們定義一個只取 $0$ 或 $1$ 的**指示變數（Indicator Variable）**，在計量經濟學中通稱為**虛擬變數（Dummy Variable）**：

$$X_i = \begin{cases} 1 & \text{若觀測值 } i \text{ 屬於該類別（例如：女性）} \\ 0 & \text{其他情況（例如：男性）} \end{cases}$$

### 1.2 虛擬變數的三大角色分類

根據虛擬變數出現在模型的左側（應變數）或右側（自變數），以及是否由個人自行選擇決定，可分為以下類型：

| 分類 | 細分／模型 | 外生性與性質 | 常見實證範例 |
|:---|:---|:---|:---|
| **虛擬自變數**<br>（放在模型右邊） | **外生虛擬變數**<br>（Exogenous Dummy） | 滿足 $E[u \mid D, \mathbf{X}] = 0$（天生或外在給定，通常無選擇偏誤） | 性別、種族、區域、州別、縣市、產業、年份虛擬變數 |
| **虛擬自變數**<br>（放在模型右邊） | **選擇性虛擬變數**<br>（Choice Dummy） | 常違反外生性 $E[u \mid D, \mathbf{X}] \neq 0 \implies$ **內生性問題（Endogeneity）** | 是否參與政策／職訓計畫、就讀公立或私立大學、是否加入工會 |
| **虛擬應變數**<br>（放在模型左邊） | **線性／非線性二元反應模型**（BRM） | **線性機率模型（LPM）**：用 OLS 估計<br>**非線性模型**：Probit、Logit（Ch. 17） | 是否就業（LFP）、是否升學、企業是否出口、貸款是否違約 |

> **直觀說明**  
> 虛擬變數就是把「是或否」的開關轉換成「1 或 0」的數字訊號，讓迴歸方程式能處理性別、地區、政策等質性特徵。特別要留心的是：同樣是 0/1 變數，「性別、出生年份」通常是外生給定的，但「是否參加職業訓練、是否念私立大學」則是人為自我選擇的結果，背後往往隱藏了個人能力或動機等未觀察因子（$u$），直接放進 OLS 容易產生內生性偏誤！

---

## 2. 虛擬變數陷阱與截距／斜率差異

### 2.1 虛擬變數陷阱（Dummy Variable Trap）

假設我們同時把「女性」和「男性」兩個互斥且窮盡（Mutually Exclusive and Exhaustive）的虛擬變數，與截距項一起放進迴歸：

$$Y_i = \beta_0 + \beta_1\,\text{female}_i + \beta_2\,\text{male}_i + u_i$$

其中：

$$\text{female}_i = \begin{cases} 1 & \text{女性} \\ 0 & \text{男性} \end{cases}, \qquad \text{male}_i = \begin{cases} 1 & \text{男性} \\ 0 & \text{女性} \end{cases}$$

#### 數學證明：為何違反 MLR.3（完全多元共線性）？

對樣本中**每一個體 $i$** 而言，因為只有男、女兩類，必定滿足恆等式：

$$\text{female}_i + \text{male}_i = 1 \quad (\text{常數截距項對應的變數})$$

這導致自變數之間存在嚴格的線性相依（違反 [[Unit5_多元線性迴歸估計整理]] 的 **MLR.3：無完全多元共線性**）。從參數識別的角度看，對任意常數 $c \neq 0$：

$$(\beta_0 + c) + (\beta_1 - c)\,\text{female}_i + (\beta_2 - c)\,\text{male}_i = \beta_0 + \beta_1\,\text{female}_i + \beta_2\,\text{male}_i + c\underbrace{(1 - \text{female}_i - \text{male}_i)}_{=\, 0}$$

無限多組 $(\beta_0 + c, \beta_1 - c, \beta_2 - c)$ 都會給出完全相同的配適值與殘差平方和！OLS 聯立方程式沒有唯一解，統計軟體會自動踢掉其中一個變數。

#### 兩種標準解法

1. **最常用做法：排除其中一個類別作為「基準組（Reference / Base / Benchmark Group）」**：
   例如保留截距與 $\text{female}_i$（以男性 $\text{female}_i = 0$ 為基準組）：
   $$Y_i = \beta_0 + \delta_0\,\text{female}_i + \cdots + u_i$$
   此時 $\beta_0$ 代表基準組（男性）的截距，$\delta_0$ 代表「女性相對於男性」的截距差異。
2. **較少用做法：排除截距項 $\beta_0$**：
   $$Y_i = \gamma_1\,\text{female}_i + \gamma_2\,\text{male}_i + u_i$$
   此時 $\gamma_1$ 直接為女性組截距、$\gamma_2$ 為男性組截距，但較難直接看兩組差異的標準誤與 $t$ 檢定。

> **直觀說明**  
> 當你知道一個人「不是女性」的時候，就已經百分之百確定他「是男性」了；多放一個 $\text{male}$ 變數完全沒帶來任何新資訊。只要有 $G$ 個互斥類別，加上截距項這個「全體基準」後，我們最多只能再放 **$G - 1$** 個虛擬變數——多放那一個就是掉進「虛擬變數陷阱」。

---

### 2.2 同時允許截距與斜率跨群組改變

考慮性別薪資差距與教育報酬率模型（參考 [[Unit9_多元迴歸進階議題整理]] 的交互作用架構）：

$$\log(\text{wage}) = \beta_0 + \delta_0\,\text{female} + \beta_1\,\text{educ} + \delta_1(\text{female} \cdot \text{educ}) + \cdots + u$$

分別寫出男性（$\text{female} = 0$）與女性（$\text{female} = 1$）的條件期望迴歸線：

- **男性迴歸線（$\text{female} = 0$）**：
  $$E[\log(\text{wage}) \mid \text{female}=0, \text{educ}] = \beta_0 + \beta_1\,\text{educ} + \cdots$$
  截距 $= \beta_0$，教育斜率 $= \beta_1$。
- **女性迴歸線（$\text{female} = 1$）**：
  $$E[\log(\text{wage}) \mid \text{female}=1, \text{educ}] = (\beta_0 + \delta_0) + (\beta_1 + \delta_1)\,\text{educ} + \cdots$$
  截距 $= \beta_0 + \delta_0$，教育斜率 $= \beta_1 + \delta_1$。

#### 三種關鍵假設檢定

| 檢定目標 | 虛無假設 $H_0$ | 統計與幾何意義 | 檢定工具 |
|:---|:---|:---|:---|
| **截距相同**<br>（在 $\text{educ}=0$ 處無落差） | $H_0: \delta_0 = 0$ | 若斜率已不同，單看 $\delta_0$ 僅代表 $\text{educ} = 0$ 處的性別差距 | 單一 $t$ 檢定 |
| **斜率相同 / 平行線**<br>（教育報酬率相同） | $H_0: \delta_1 = 0$ | 若成立，男女迴歸線平行，性別對數薪資差距在任何學歷下皆固定為 $\delta_0$ | 單一 $t$ 檢定 |
| **兩條迴歸線完全重合**<br>（截距與斜率皆無差異） | $H_0: \delta_0 = \delta_1 = 0$ | 男女在該模型下對薪資的決定機制完全相同（截距與教育報酬都一樣） | **聯合 $F$ 檢定**（$q=2$） |

---

## 3. $\log(Y)$ 模型中虛擬變數係數的精確詮釋

當應變數取自然對數 $\log(Y)$ 時，虛擬變數的係數不能像連續變數直接照抄為精確百分比變化，特別是當係數絕對值較大時。

### 3.1 切換基準組時的數值對稱與百分比非對稱

考慮講義實證式（利用 $\text{female}_i = 1 - \text{male}_i$ 改寫）：

$$\widehat{\log(\text{wage})} = 0.417 - 0.297\,\text{female} + \cdots = 0.417 - 0.297(1 - \text{male}) + \cdots = 0.120 + 0.297\,\text{male} + \cdots$$

注意兩件事：**斜率絕對值完全對稱**（$-0.297$ vs. $+0.297$），但轉換成**精確百分比差異時卻不對稱**！

#### 完整推導

1. **以男性為基準組（$\hat{\beta}_{\text{female}} = -0.297$）**：
   $$\widehat{\log(\text{wage}_F)} - \widehat{\log(\text{wage}_M)} = -0.297 \implies \log\!\left(\frac{\widehat{\text{wage}}_F}{\widehat{\text{wage}}_M}\right) = -0.297$$
   - **近似百分比差異**：約 $-29.7\%$（即女性平均薪資比男性低約 $29.7\%$）。
   - **精確百分比差異**（兩邊取指數減 $1$）：
     $$\frac{\widehat{\text{wage}}_F - \widehat{\text{wage}}_M}{\widehat{\text{wage}}_M} = \frac{\widehat{\text{wage}}_F}{\widehat{\text{wage}}_M} - 1 = e^{-0.297} - 1 \approx 0.743 - 1 = -0.257 \quad (-25.7\%)$$

2. **以女性為基準組（$\hat{\beta}_{\text{male}} = +0.297$）**：
   $$\widehat{\log(\text{wage}_M)} - \widehat{\log(\text{wage}_F)} = +0.297 \implies \log\!\left(\frac{\widehat{\text{wage}}_M}{\widehat{\text{wage}}_F}\right) = +0.297$$
   - **近似百分比差異**：約 $+29.7\%$（即男性平均薪資比女性高約 $29.7\%$）。
   - **精確百分比差異**：
     $$\frac{\widehat{\text{wage}}_M - \widehat{\text{wage}}_F}{\widehat{\text{wage}}_F} = \frac{\widehat{\text{wage}}_M}{\widehat{\text{wage}}_F} - 1 = e^{0.297} - 1 \approx 1.346 - 1 = +0.346 \quad (+34.6\%)$$

#### 為何會不對稱？

精確百分比取決於**分母是誰**！舉個簡單例子：若女性薪資為 $74.3$ 元、男性薪資為 $100$ 元，女性比男性少了 $25.7/100 = 25.7\%$，但反過來以較小的 $74.3$ 為分母，男性比女性多了 $25.7/74.3 = 34.6\%$。而對數差（$\log W_F - \log W_M = -0.297$）沒有分母不對稱的問題，故實證上若報告對數點差近似值，常簡潔陳述為：「控制其他條件後，性別薪資差距約為 $29.7\%$（The gender wage gap is about $29.7\%$）」。

> **直觀說明**  
> 股票從 100 元跌到 75 元是「跌 25%」，但從 75 元漲回 100 元卻要「漲 33.3%」！精確百分比會因為「用誰當基準（分母）」而產生巨大不對稱；而 $\log$ 差值（$-0.297$ 與 $+0.297$）就像相對數線上的純粹對稱距離，只要用精確公式 $e^{\hat{\delta}} - 1$ 就能隨時還原出任何一方為基準的精確百分比。

---

## 4. 多類別虛擬變數與交互作用（Multiple Categories & Interactions）

當定性資訊涉及兩個以上維度交織（例如「性別：男／女」$\times$「婚姻：單身／已婚」，共 $2 \times 2 = 4$ 種互斥組合），我們有**兩種完全等價的模型設定方式**，各自擅長檢定不同的問題。

### 4.1 兩種等價的模型寫法

假設所有解釋變數都是虛擬變數（以**單身男性 Single Men** 作為共同基準組）：

- **寫法 (1)：分組飽和虛擬變數（Cell Dummies）**
  $$\log(\text{wage}) = \beta_0 + \beta_1(\text{married}\cdot\text{male}) + \beta_2(\text{married}\cdot\text{female}) + \beta_3(\text{single}\cdot\text{female}) + u$$

- **寫法 (2)：主效果 + 交互作用項（Main Effects + Interaction）**
  $$\log(\text{wage}) = \alpha_0 + \alpha_1\,\text{female} + \alpha_2\,\text{married} + \alpha_3(\text{female} \times \text{married}) + u$$

### 4.2 完整推導：四組預期薪資與係數一對一對照

將四種身分的虛擬變數組合 $(0/1)$ 代入模型 (1) 與模型 (2)，比較每個格子（Cell）的條件期望值：

| 性別 ＼ 婚姻狀況 | 單身（Single） | 已婚（Married） |
|:---|:---|:---|
| **男性（Men）** | **(1)** $\beta_0$ <br> **(2)** $\alpha_0$ | **(1)** $\beta_0 + \beta_1$ <br> **(2)** $\alpha_0 + \alpha_2$ |
| **女性（Women）** | **(1)** $\beta_0 + \beta_3$ <br> **(2)** $\alpha_0 + \alpha_1$ | **(1)** $\beta_0 + \beta_2$ <br> **(2)** $\alpha_0 + \alpha_1 + \alpha_2 + \alpha_3$ |

由四個格子的值必須嚴格相等，解出**兩組係數的精確代數轉換關係**：

1. 單身男性：$\beta_0 = \alpha_0$
2. 已婚男性：$\beta_0 + \beta_1 = \alpha_0 + \alpha_2 \implies \beta_1 = \alpha_2$（男性婚姻溢酬）
3. 單身女性：$\beta_0 + \beta_3 = \alpha_0 + \alpha_1 \implies \beta_3 = \alpha_1$（單身者性別差距）
4. 已婚女性：$\beta_0 + \beta_2 = \alpha_0 + \alpha_1 + \alpha_2 + \alpha_3 \implies \beta_2 = \alpha_1 + \alpha_2 + \alpha_3$

進而從 (4) 拆解出**交互作用項係數 $\alpha_3$ 的雙重差異（Difference-in-Differences）意義**：

$$\alpha_3 = \beta_2 - \beta_1 - \beta_3 = \underbrace{(\beta_2 - \beta_3)}_{\text{女性婚姻差異}} - \underbrace{\beta_1}_{\text{男性婚姻差異}} = \underbrace{(\beta_2 - \beta_1)}_{\text{已婚群體性別差異}} - \underbrace{\beta_3}_{\text{單身群體性別差異}}$$

#### 兩模型衍生差異對照表

| 比較項目 | 模型 (1) 表達式 | 模型 (2) 表達式 |
|:---|:---|:---|
| **男性婚姻差異**（已婚男 $-$ 單身男） | $\beta_1$ | $\alpha_2$ |
| **女性婚姻差異**（已婚女 $-$ 單身女） | $\beta_2 - \beta_3$ | $\alpha_2 + \alpha_3$ |
| **已婚性別差異**（已婚女 $-$ 已婚男） | $\beta_2 - \beta_1$ | $\alpha_1 + \alpha_3$ |
| **單身性別差異**（單身女 $-$ 單身男） | $\beta_3$ | $\alpha_1$ |
| **$\alpha_3$ 的詮釋** | $(\beta_2 - \beta_3) - \beta_1$ | 女性婚姻溢酬與男性婚姻溢酬之差<br>（或已婚與單身之間性別薪資差距的變化） |

### 4.3 模型 (1) vs. 模型 (2) 的實證檢定分工與數字驗證

以講義第 10 頁估計結果為例（括號為標準誤）：

$$\text{(1)}\quad \widehat{\log(\text{wage})} = \underset{(0.100)}{0.321} + \underset{(0.055)}{0.213}(\text{married}\cdot\text{male}) - \underset{(0.058)}{0.198}(\text{married}\cdot\text{female}) - \underset{(0.056)}{0.110}(\text{single}\cdot\text{female}) + \cdots$$

$$\text{(2)}\quad \widehat{\log(\text{wage})} = \underset{(0.100)}{0.321} - \underset{(0.056)}{0.110}\,\text{female} + \underset{(0.055)}{0.213}\,\text{married} - \underset{(0.072)}{0.301}(\text{female} \times \text{married}) + \cdots$$

驗證等價性：
- 已婚女性相對於單身男性：模型 (1) 直接讀出 **$-0.198$**；模型 (2) 為 $-0.110 + 0.213 - 0.301 =$ **$-0.198$**。
- 女性婚姻差異：模型 (1) 為 $-0.198 - (-0.110) = -0.088$；模型 (2) 為 $0.213 - 0.301 = -0.088$。
- **何時用哪個模型？**
  - **用模型 (1)**：想直接檢定「各組相對於基準組（單身男性）是否有顯著薪資差距」（如 $H_0: \beta_1 = 0$ 或 $H_0: \beta_2 = 0$），標準誤直接呈現在報表上！
  - **用模型 (2)**：想檢定「性別薪資差距是否會因婚姻狀況不同而改變」（或婚姻溢酬是否因性別而異）：
    - 性別差距 $= \alpha_1 + \alpha_3 \cdot \text{married}$；婚姻溢酬 $= \alpha_2 + \alpha_3 \cdot \text{female}$。
    - 兩者都只需直接檢定交互作用項 **$H_0: \alpha_3 = 0$**！（此例 $t = -0.301 / 0.072 \approx -4.18$，高度顯著：婚姻帶給男性 $+21.3\%$ 對數薪資溢酬，卻帶給女性額外 $-30.1\%$ 的折價，使婚姻溢酬轉負）。

> **直觀說明**  
> 模型 (1) 和模型 (2) 就像用兩種不同方式形容同一張 2×2 的四格帳單：模型 (1) 把另外三格相對於「基準格（單身男）」的價差直接寫出來，方便一對一跟基準比；模型 (2) 則是先切出「女性基本差價」和「已婚基本加價」，再把兩者疊加時額外產生的「化學反應（交互作用 $\alpha_3$）」單獨抽出來，讓你一眼看出「結婚對男生的加薪效果和對女生的影響是否一樣」。

---

## 5. 納入順序資訊（Ordinal Information）

很多變數雖然用數字編碼，但數字只代表**順序等級（Ordinal）**，相鄰等級之間的實質差距未必相等，例如城市信用評等（Credit Rating）：

$$\text{CR} \in \{0, 1, 2, 3, 4\} \quad (\text{由最差 } 0 \text{ 依序排至最佳 } 4)$$

### 5.1 線性模型 vs. 虛擬變數拆解模型

- **模型 (A) 強迫線性設定**：
  $$\text{MBR} = \beta_0 + \beta_1\,\text{CR} + \cdots + u$$
  *(其中 $\text{MBR}$ 為市政債券利率)*。此模型隱含一個很強的假設：信用評等從 $0 \to 1$、$1 \to 2$、$2 \to 3$、$3 \to 4$，**每一級降低利率的效果都完全相等（都是 $\beta_1$）**！
- **模型 (B) 彈性虛擬變數設定**：將每個等級拆開為獨立虛擬變數（以 $\text{CR} = 0$ 為基準組）：
  $$\text{MBR} = \beta_0 + \delta_1\,CR_1 + \delta_2\,CR_2 + \delta_3\,CR_3 + \delta_4\,CR_4 + \cdots + u$$
  其中 $CR_k = \mathbf{1}\{\text{CR} = k\}$（$k = 1, 2, 3, 4$）。此時各級相對於 $\text{CR}=0$ 的效果分別是 $\delta_1, \delta_2, \delta_3, \delta_4$，可自由跳躍。

### 5.2 如何檢定「$\text{CR}$ 對 $\text{MBR}$ 具有固定邊際效果」？

回答講義第 11 頁的核心提問：**How would you test the hypothesis that CR has a constant effect on MBR?**

#### 步驟 1：寫出每一級的邊際效果

在模型 (B) 中，相鄰評等之間的跳躍效果為：
- $0 \to 1$ 的變化：$\delta_1 - 0 = \delta_1$
- $1 \to 2$ 的變化：$\delta_2 - \delta_1$
- $2 \to 3$ 的變化：$\delta_3 - \delta_2$
- $3 \to 4$ 的變化：$\delta_4 - \delta_3$

#### 步驟 2：設定固定效果的虛無假設 $H_0$

若 $\text{CR}$ 具有**固定邊際效果（Constant Effect）**，上述四個相鄰落差必須全部相等：

$$\delta_1 = \delta_2 - \delta_1 = \delta_3 - \delta_2 = \delta_4 - \delta_3$$

等價寫為 $q = 3$ 個線性限制：

$$H_0: \delta_2 = 2\delta_1, \quad \delta_3 = 3\delta_1, \quad \delta_4 = 4\delta_1$$

#### 步驟 3：利用模型比較型 $F$ 檢定執行檢定

注意到若將 $H_0$（$\delta_k = k\delta_1$）代入模型 (B)：

$$\delta_1 CR_1 + 2\delta_1 CR_2 + 3\delta_1 CR_3 + 4\delta_1 CR_4 = \delta_1\underbrace{(1\cdot CR_1 + 2\cdot CR_2 + 3\cdot CR_3 + 4\cdot CR_4)}_{\equiv \, \text{CR}}$$

**模型 (A) 恰好就是模型 (B) 在 $H_0$ 成立下的受限制模型（Restricted Model）！**
因此只需分別估計：
- **無限制模型 (B)** $\implies$ 得殘差平方和 $SSR_{ur}$（自由度 $n - k_{ur} - 1$）
- **受限制模型 (A)** $\implies$ 得殘差平方和 $SSR_r$（少了 $q = 3$ 個參數）

代入 [[Unit6_多元迴歸推論整理]] 的 $F$ 檢定公式：

$$F = \frac{(SSR_r - SSR_{ur}) / 3}{SSR_{ur} / (n - k_{ur} - 1)} \sim F_{3,\; n - k_{ur} - 1} \quad (\text{在 CLM 與 } H_0 \text{ 下})$$

若拒絕 $H_0$，表示評等上升並非等距影響利率（例如從垃圾級跳到投資級的一步影響特別巨大），此時必須採用更彈性的虛擬變數模型 (B)，不可直接把 $\text{CR}$ 當連續線性變數放入迴歸！

> **直觀說明**  
> 信用評等 0、1、2、3、4 雖然寫成數字，但它們其實是「金牌、銀牌、銅牌」或「優、良、可、差」的標籤。直接把它當成數字放進迴歸，等於硬性規定「從第 4 名進步到第 3 名」和「從第 2 名進步到第 1 名」的省息效果一模一樣。拆成 4 個虛擬變數就像讓每個等級各自獨立報價，再用 $F$ 檢定檢查這些報價是不是剛好排成一條等差直線。

---

## 6. 跨群組迴歸檢定與 Chow Test

如果我們想檢定**整個迴歸模型**（包含截距和**所有**自變數斜率）在兩個群組（例如男性 vs. 女性、政策前 vs. 政策後）之間是否完全相同，可以使用完全交互作用模型或經典的 **Chow Test**。

### 6.1 完全交互作用模型（Unrestricted Pooled Regression）

以大學運動員的學期成績模型為例：

$$\text{cumgpa} = \beta_0 + \beta_1\,\text{sat} + \beta_2\,\text{hsperc} + \beta_3\,\text{tothrs} + u$$

欲檢定男、女運動員的截距或任何斜率是否有差異，必須建立允許**所有參數皆可因性別而異**的無限制模型（把 $\text{female}$ 與每一個自變數都做交互作用）：

$$\text{cumgpa} = \beta_0 + \delta_0\,\text{female} + \beta_1\,\text{sat} + \delta_1(\text{female}\cdot\text{sat}) + \beta_2\,\text{hsperc} + \delta_2(\text{female}\cdot\text{hsperc}) + \beta_3\,\text{tothrs} + \delta_3(\text{female}\cdot\text{tothrs}) + u$$

- 此無限制模型共包含 $2(k+1) = 2 \times 4 = 8$ 個參數，自由度為 $df_{ur} = n - 8$。
- **虛無假設**（所有性別差異皆為零，即兩群組共用同一條迴歸方程）：
  $$H_0: \delta_0 = \delta_1 = \delta_2 = \delta_3 = 0 \quad (q = k + 1 = 4 \text{ 個排除限制})$$
- **檢定統計量**：
  $$F = \frac{(SSR_r - SSR_{ur}) / 4}{SSR_{ur} / (n - 8)} \sim F_{4,\; n - 8}$$
  其中 $SSR_r$ 是不放任何 $\text{female}$ 與交互作用項的**合併迴歸（Pooled Regression）**所得的殘差平方和。

### 6.2 推導經典 Chow Test（利用子樣本迴歸分解 $SSR_{ur}$）

在實證中，還有另一種完全等價且計算更直覺的方法——直接把資料拆成兩組各自跑迴歸！

#### 代數證明：$SSR_{ur} = SSR_1 + SSR_2$

將總目標函數（完全交互作用模型的殘差平方和）按群組 1（$\text{female} = 0$，樣本數 $n_1$）與群組 2（$\text{female} = 1$，樣本數 $n_2$，$n_1 + n_2 = n$）拆開：

$$\sum_{i=1}^n \hat{u}_i^2 = \sum_{i \in G_1} \Big(Y_i - \mathbf{X}_i'\boldsymbol{\beta}\Big)^2 + \sum_{i \in G_2} \Big(Y_i - \mathbf{X}_i'(\boldsymbol{\beta} + \boldsymbol{\delta})\Big)^2$$

令 $\boldsymbol{\gamma}_1 \equiv \boldsymbol{\beta}$ 與 $\boldsymbol{\gamma}_2 \equiv \boldsymbol{\beta} + \boldsymbol{\delta}$。因為 $\boldsymbol{\beta}$ 與 $\boldsymbol{\delta}$ 皆可自由變動，$\boldsymbol{\gamma}_1$ 與 $\boldsymbol{\gamma}_2$ 之間**沒有任何共同參數約束**！因此最小化總和就完全等價於**分別獨立最小化兩組各自的平方和**：
- 用群組 1 子樣本跑原模型 $\implies$ 得 $\hat{\boldsymbol{\gamma}}_1$ 與 $SSR_1$。
- 用群組 2 子樣本跑原模型 $\implies$ 得 $\hat{\boldsymbol{\gamma}}_2$ 與 $SSR_2$。

於是必然有：

$$SSR_{ur} = SSR_1 + SSR_2, \qquad df_{ur} = (n_1 - k - 1) + (n_2 - k - 1) = n - 2(k + 1)$$

記合併樣本（受限模型）殘差平方和為 $SSR_P$（即 $SSR_r$），代入 $F$ 統計量即為經典 **Chow 檢定統計量（Chow Test）**：

$$\boxed{F_{\text{Chow}} = \frac{\big[SSR_P - (SSR_1 + SSR_2)\big] / (k + 1)}{(SSR_1 + SSR_2) / \big[n - 2(k + 1)\big]} \sim F_{k+1,\; n - 2(k+1)}}$$

#### Chow Test 的隱藏限制與注意事項

1. **假設兩群組誤差同質變異（$\sigma_1^2 = \sigma_2^2$）**：傳統 Chow Test 仰賴 MLR.5（包含「兩群組誤差變異數相同」）。若男性與女性的誤差變異數不同，傳統 $F_{\text{Chow}}$ 會失效，此時應使用完全交互作用模型搭配[[Unit8_異質變異數整理]]的**異質變異數穩健 Wald 檢定**。
2. **檢定過度籠統**：若只要單獨檢定「截距不同但斜率相同」（即只放 $\delta_0\,\text{female}$），不能直接用 Chow Test，必須用上述無限制模型做個別限制的 $F$ 或 $t$ 檢定。

> **直觀說明**  
> Chow Test 問的是：「我們應該把男女生混在一起共用同一套公式（合併模型），還是應該徹底分家、男生女生各自用自己的公式（分組模型）？」如果分家之後兩組的總殘差平方和 $SSR_1 + SSR_2$ 比混在一起時的 $SSR_P$ 大幅縮小到統計顯著的程度，就代表這兩群人的行為結構真的截然不同，不該混為一談！

---

## 7. 虛擬應變數：線性機率模型（LPM）

當**應變數 $Y$ 本身也是 $0/1$ 二元虛擬變數**（例如：是否進入勞動市場、是否上大學、貸款是否違約），且我們仍直接使用普通最小平方法（OLS）建立線性模型時，這個模型稱為**線性機率模型（Linear Probability Model, LPM）**。

### 7.1 模型設定與機率詮釋

令 $Y \in \{0, 1\}$，$\mathbf{X} = (1, X_1, \dots, X_k)'$，假設零條件均值 MLR.4（$E[u \mid \mathbf{X}] = 0$）成立：

$$Y = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k + u = \mathbf{X}'\boldsymbol{\beta} + u$$

#### 為什麼条件期望就是「事件發生機率」？

因為 $Y$ 只取 $1$ 和 $0$ 兩個值（服從白努利分配），由離散期望值定義：

$$E[Y \mid \mathbf{X}] = 1 \cdot \Pr(Y = 1 \mid \mathbf{X}) + 0 \cdot \Pr(Y = 0 \mid \mathbf{X}) = \Pr(Y = 1 \mid \mathbf{X})$$

另一方面，對模型兩邊取條件期望（配合 $E[u \mid \mathbf{X}] = 0$）：

$$E[Y \mid \mathbf{X}] = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k = \mathbf{X}'\boldsymbol{\beta}$$

合併兩式即得 LPM 的核心意義：

$$\boxed{\Pr(Y = 1 \mid \mathbf{X}) = \beta_0 + \beta_1 X_1 + \cdots + \beta_k X_k = \mathbf{X}'\boldsymbol{\beta}}$$

- **斜率係數的詮釋（反應機率）**：
  $$\frac{\partial E[Y \mid \mathbf{X}]}{\partial X_j} = \frac{\partial \Pr(Y = 1 \mid \mathbf{X})}{\partial X_j} = \beta_j$$
  代表在其他條件固定下，$X_j$ 每增加 1 單位，「$Y = 1$ 發生的機率」平均改變 $\beta_j$（即 $\beta_j \times 100$ 個百分點）。
- **配適值的詮釋（預測機率）**：
  $$\hat{Y}_i = \widehat{E}[Y_i \mid \mathbf{X}_i] = \widehat{\Pr}(Y_i = 1 \mid \mathbf{X}_i) = \hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \cdots + \hat{\beta}_k X_{ik}$$

### 7.2 LPM 的先天缺陷與補救方案

儘管 LPM 用 OLS 估計非常簡單、係數極易解讀，但它在數學結構上有三大先天問題：

#### 缺陷 1：預測機率可能超出 $[0, 1]$ 區間
因為 $\hat{\beta}_0 + \hat{\beta}_1 X_{i1} + \cdots + \hat{\beta}_k X_{ik}$ 是一條無界的直線／超平面，當自變數取到較極端值時，計算出的預測機率 $\hat{Y}_i$ **可能小於 $0$ 或大於 $1$**，這在機率定義上顯然不合理（講義稱 *"A little embarrassing!"*）。此外，它也強迫每單位 $X_j$ 帶來的機率邊際效果永遠線性固定，這在實務中常與邊際遞減直覺不符（例如在機率接近 $0$ 或 $1$ 時，效果應趨於平緩）。

#### 缺陷 2：LPM **天生具有異質變異數**（必然違反 MLR.5！）

**完整數學證明**：

**步驟 1**：給定 $\mathbf{X}$，因為 $\mathbf{X}'\boldsymbol{\beta}$ 是常數，誤差項 $u = Y - \mathbf{X}'\boldsymbol{\beta}$ 的條件變異數等於 $Y$ 的條件變異數：

$$\text{Var}(u \mid \mathbf{X}) = \text{Var}(Y - \mathbf{X}'\boldsymbol{\beta} \mid \mathbf{X}) = \text{Var}(Y \mid \mathbf{X})$$

**步驟 2**：展開條件變異數定義：

$$\text{Var}(Y \mid \mathbf{X}) = E[Y^2 \mid \mathbf{X}] - \big(E[Y \mid \mathbf{X}]\big)^2$$

**步驟 3**：利用二元變數核心代數性質——因為 $Y \in \{0, 1\}$，有 $0^2 = 0$ 且 $1^2 = 1$，故 **$Y^2 = Y$ 恆成立**！因此 $E[Y^2 \mid \mathbf{X}] = E[Y \mid \mathbf{X}]$：

$$\text{Var}(u \mid \mathbf{X}) = E[Y \mid \mathbf{X}] - \big(E[Y \mid \mathbf{X}]\big)^2 = E[Y \mid \mathbf{X}]\big(1 - E[Y \mid \mathbf{X}]\big)$$

**步驟 4**：代入 $E[Y \mid \mathbf{X}] = \mathbf{X}'\boldsymbol{\beta}$：

$$\boxed{\text{Var}(u \mid \mathbf{X}) = (\mathbf{X}'\boldsymbol{\beta})(1 - \mathbf{X}'\boldsymbol{\beta})}$$

這就是白努利分配變異數 $p(1-p)$！除非所有斜率係數全為 $0$，否則 $(\mathbf{X}'\boldsymbol{\beta})(1 - \mathbf{X}'\boldsymbol{\beta})$ **必然依賴 $\mathbf{X}_1, \dots, \mathbf{X}_k$ 而變動**，因此 **LPM 天生違反 MLR.5，傳統 OLS 標準誤全部無效！**

#### 缺陷 3：誤差項不服從常態分配（違反 MLR.6）
給定 $\mathbf{X}$，誤差 $u$ 只能取兩個離散值：$1 - \mathbf{X}'\boldsymbol{\beta}$ 與 $-\mathbf{X}'\boldsymbol{\beta}$，絕非連續常態分配。因此推論只能仰賴大樣本漸近理論（CLT）。

#### 兩種補救方法比較

| 補救途徑 | 作法 | 優點 | 缺點／限制 |
|:---|:---|:---|:---|
| **途徑 A：WLS** | 設 $\hat{h}_i = \hat{Y}_i(1 - \hat{Y}_i)$，用權重 $1/\sqrt{\hat{h}_i}$ 做 WLS | 理論上可提升估計效率 | 若樣本中有 $\hat{Y}_i \le 0$ 或 $\hat{Y}_i \ge 1$，會導致 $\hat{h}_i \le 0$，**根本無法開根號或除以零！**（需先截斷修正） |
| **途徑 B：OLS + 穩健標準誤**⭐ | 保留 OLS 點估計，換用 [[Unit8_異質變異數整理]] 的 White 穩健標準誤 | **完全不受 $\hat{Y}_i \notin (0,1)$ 影響**，實作簡便且大樣本推論有效 | 點估計不如理想 WLS 有效率（但遠比處理負權重安全），**為經濟學實證首選** |

*(註：若希望預測機率嚴格落在 $(0,1)$ 內且邊際效果呈現 S 型曲線，則需使用第 17 章的非線性二元選擇模型 **Probit** 或 **Logit**。)*

### 7.3 實證範例：已婚女性勞動參與率（MROZ 資料集，$n = 753$）

令應變數 $\text{inlf} = 1$ 代表女性進入勞動市場，OLS 估計結果如下（括號為標準誤）：

$$\begin{aligned}
\widehat{\text{inlf}} &= \underset{(0.154)}{0.586} - \underset{(0.0014)}{0.0034}\,\text{nwifeinc} + \underset{(0.007)}{0.038}\,\text{educ} + \underset{(0.006)}{0.039}\,\text{exper} - \underset{(0.00018)}{0.0006}\,\text{exper}^2 \\
&\quad - \underset{(0.002)}{0.016}\,\text{age} - \underset{(0.034)}{0.262}\,\text{kidslt6} + \underset{(0.013)}{0.013}\,\text{kidsge6}, \qquad n = 753,\; R^2 = 0.264
\end{aligned}$$

#### 係數解讀重點

1. **教育年數（$\hat{\beta}_{\text{educ}} = 0.038$）**：其他條件不變下，教育每多 1 年，女性進入勞動市場的機率平均提高 **$0.038$（$3.8$ 個百分點）**。
2. **家庭其他所得（$\hat{\beta}_{\text{nwifeinc}} = -0.0034$）**：*(註：講義第 16 頁文字簡寫漏了負號，依回歸式應為 $-0.0034$)*。若丈夫或其他非己收入增加 $10$ 單位（$\$10,000$ 美元，1975 年幣值），勞動參與機率下降 $0.0034 \times 10 = 0.034$（**$3.4$ 個百分點**），效果相對溫和。
3. **工作經驗二次項（$\hat{\beta}_{\text{exper}} = 0.039,\; \hat{\beta}_{\text{exper}^2} = -0.0006$）**：
   - 偏效果：$\widehat{PE}_{\text{exper}} = 0.039 - 0.0012\,\text{exper}$（存在邊際遞減效果）。
   - 轉折點：$\text{exper}^* = \frac{0.039}{2 \times 0.0006} = 32.5$ 年；在 753 位女性中僅 13 位經驗超過 32 年，故對絕大多數樣本而言，經驗增加對勞參率仍維持正向影響。
4. **幼齡子女 vs. 學齡子女**：
   - 6 歲以下幼兒數（$\hat{\beta}_{\text{kidslt6}} = -0.262$）：多一名 6 歲以下幼兒，女性勞參機率**大幅下降 $26.2$ 個百分點**（極具影響力）。
   - 6 歲以上子女數（$\hat{\beta}_{\text{kidsge6}} = 0.013$）：係數極小且不顯著（$t = 1$）。
5. **預測值超出 $[0, 1]$ 檢視**：
   - 在 753 位女性中，有 **33 位**的預測機率落在 $[0, 1]$ 區間之外。
   - 例如固定 $\text{nwifeinc}=50, \text{exper}=5, \text{age}=30, \text{kidsge6}=0$，教育區間觀察值為 $5 \sim 17$ 年：
     $$\widehat{\Pr}(\text{inlf}=1 \mid \cdot) = \begin{cases} -0.146 + 0.038\,\text{educ} & \text{當 } \text{kidslt6} = 1 \\ 0.116 + 0.038\,\text{educ} & \text{當 } \text{kidslt6} = 0 \end{cases}$$
     可見當 $\text{kidslt6} = 1$ 且 $\text{educ} = 5$ 時，預測值為 $-0.146 + 0.190 = 0.044$（若 $\text{educ} < 3.84$ 即會變負值）；這正說明預測機率是否超出 $[0,1]$，取決於其餘解釋變數被固定在什麼水準。

> **直觀說明**  
> 線性機率模型（LPM）就像用「直尺」去量一個本來應該在 0% 到 100% 之間平滑彎曲的機率 S 曲線：在中間地帶（例如參與機率 30%~70%），直尺算得又快又準、斜率一目了然；但只要往兩端極端條件走太遠，直尺就會戳出 0% 以下或 100% 以上。更關鍵的是，因為「是/非」結果的波動大小天生就等於 $p(1-p)$（50% 時最難猜、變異最大；99% 時幾乎確定、變異很小），所以用 LPM 時**一定要記得搭配 White 穩健標準誤**！

---

## 8. 總結核心架構圖

### ASCII 知識架構圖

```
                ┌──────────────────────────────────────────────────────┐
                │     Unit 10：定性資訊與虛擬變數（Qualitative Info）   │
                └───────────────────────────┬──────────────────────────┘
                                            │
              ┌─────────────────────────────┴─────────────────────────────┐
              ▼                                                           ▼
┌───────────────────────────────────────────┐               ┌───────────────────────────────────────────┐
│        虛擬自變數（右側 D = 0 / 1）        │               │        虛擬應變數（左側 Y = 0 / 1）        │
└─────────────────────┬─────────────────────┘               └─────────────────────┬─────────────────────┘
                      │                                                           │
    ┌─────────────────┼─────────────────┬─────────────────┐                       ▼
    ▼                 ▼                 ▼                 ▼           ┌───────────────────────────┐
┌─────────┐     ┌───────────┐     ┌───────────┐     ┌───────────┐     │ 線性機率模型（LPM）        │
│基本性質 │     │多類別交互 │     │順序資訊   │     │跨群組檢定 │     │ Pr(Y=1|X) = X'β           │
│• 陷阱： │     │(1) 分組法 │     │(CR 0~4)   │     │ Chow Test │     │ • 優：易估計、易解讀       │
│  ∑D = 1 │     │    對基準 │     │ 拆虛擬變數│     │ SSR_ur =  │     │ • 缺1：Ŷ 可超出 [0, 1]     │
│• log(Y) │     │(2) 交互項 │     │ 檢定等距：│     │ SSR₁+SSR₂ │     │ • 缺2：天生異質變異！      │
│  精確％ │     │    檢定 α₃│     │ δ_k = kδ₁ │     │ (前提：   │     │   Var(u|X)=X'β(1-X'β)     │
│  e^δ-1  │     │  (DID結構)│     │ (q=3 F檢定)│     │  σ₁²=σ₂²) │     │ → 必用 White 穩健標準誤！ │
└─────────┘     └───────────┘     └───────────┘     └───────────┘     └───────────────────────────┘
```

### 跨單元知識橋接

| 前置單元概念 | Unit 10 的應用與對應 |
|:---|:---|
| [[Unit5_多元線性迴歸估計整理]] MLR.3（無完全共線性） | 虛擬變數陷阱（$1 = \text{female} + \text{male}$）是違反 MLR.3 最經典的實務錯誤；另外區分外生虛擬變數 vs. 選擇性虛擬變數（內生性）。 |
| [[Unit6_多元迴歸推論整理]] 聯合 $F$ 檢定與模型比較 | 應用於檢定男女迴歸線重合（$H_0: \delta_0 = \delta_1 = 0$）、順序變數固定邊際效果（$\delta_k = k\delta_1$）以及跨群組 Chow Test。 |
| [[Unit8_異質變異數整理]] 條件異質變異數與穩健標準誤 | LPM 誤差變異數 $(\mathbf{X}'\boldsymbol{\beta})(1 - \mathbf{X}'\boldsymbol{\beta})$ 天生違反 MLR.5，成為實務上最需要 White 穩健標準誤的典型案例。 |
| [[Unit9_多元迴歸進階議題整理]] 對數精確百分比與交互作用 | 延伸應用於 $\log(Y)$ 模型中虛擬變數切換基準組時的百分比非對稱性（$e^{\hat{\delta}} - 1$）與多類別交互作用（$\text{female} \times \text{married}$）。 |
