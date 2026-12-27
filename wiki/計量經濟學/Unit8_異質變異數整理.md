---
tags:
  - 計量經濟學
  - 迴歸分析
  - Unit8
aliases:
  - 異質變異數
  - Heteroskedasticity
  - WLS
  - FGLS
  - 穩健標準誤
  - White標準誤
up: "[[計量經濟學索引]]"
related: "[[Unit7_OLS漸近理論整理]]"
---

# Unit 8：異質變異數（Heteroskedasticity）概念整理

> **來源**：Introductory Econometrics I — Unit 8: Heteroskedasticity  
> Instructor: Jen-Che Liao｜National Chengchi University｜December 3, 2026  
> 參考教材：Wooldridge Chapter 8

---

## 目錄

1. [條件異質變異數的定義（Conditional Heteroskedasticity）](#1-條件異質變異數的定義conditional-heteroskedasticity)
2. [異質變異數的後果（Consequences of Heteroskedasticity）](#2-異質變異數的後果consequences-of-heteroskedasticity)
3. [WLS 方法：已知異質變異數形式（Weighted Least Squares）](#3-wls-方法已知異質變異數形式weighted-least-squares)
4. [WLS 未知形式：可行一般化最小平方法（FGLS）](#4-wls-未知形式可行一般化最小平方法fgls)
5. [現代主流方法：OLS + 異質變異數穩健標準誤（White SE）](#5-現代主流方法ols--異質變異數穩健標準誤white-se)
6. [異質變異數穩健的 $t$ 檢定與 Wald 檢定](#6-異質變異數穩健的-t-檢定與-wald-檢定)
7. [方法比較與總結核心架構圖](#7-方法比較與總結核心架構圖)

---

## 1. 條件異質變異數的定義（Conditional Heteroskedasticity）

在 [[Unit5_多元線性迴歸估計整理]] 與 [[Unit7_OLS漸近理論整理]] 中，我們依賴 **MLR.5（同質變異數假設）** 來推導估計量的變異數公式、證明 BLUE 性質，以及建立大樣本常態推論。然而在實證經濟學的橫斷面資料中，MLR.5 經常被違反。

### 1.1 無條件 vs. 條件同質變異數

必須嚴格區分「無條件」與「條件」兩種變異數性質：

1. **無條件同質變異數（Unconditional Homoskedasticity）**：
   $$\text{Var}(u_i) = \text{常數}$$
   只要隨機樣本滿足 i.i.d.（MLR.2），每個觀測值的邊際分配相同，無條件變異數自然是常數。**但這對迴歸推論沒有幫助**，因為我們評估標準誤時是給定 $\mathbf{X}$ 條件下的波動。

2. **條件同質變異數（Conditional Homoskedasticity / MLR.5）**：
   $$\text{Var}(u_i \mid X_{i1}, \dots, X_{ik}) = \sigma^2 \quad (\text{與 } \mathbf{X}_i \text{ 無關的常數})$$
   代表無論解釋變數取值多大或多小，誤差項的分散程度都完全一致。

3. **條件異質變異數（Conditional Heteroskedasticity）**：
   $$\text{Var}(u_i \mid X_{i1}, \dots, X_{ik}) \neq \sigma^2 \quad (\text{為 } \mathbf{X}_i \text{ 的非常數函數 } \sigma^2(\mathbf{X}_i))$$
   一旦給定解釋變數後，誤差項的變異數隨著 $X$ 的水準而改變，即違反 MLR.5，稱為**異質變異數**。

### 1.2 實證範例

| 研究主題 | 解釋變數 $X$ | 誤差項變異數為何隨 $X$ 改變？ |
|:---|:---|:---|
| **家戶消費函數** | 家庭所得（$\text{income}$） | 低所得家庭的支出幾乎全花在必需品，差異很小；高所得家庭有充裕的選擇空間，消費金額的離散程度大增（$\text{Var}(u \mid \text{income})$ 隨所得遞增）。 |
| **工資方程式** | 教育年數（$\text{educ}$） | 高學歷者的職業選擇從基層研究員到高薪執行長或創業家都有，未觀察能力與運氣造成的薪資分散度遠高於低學歷群體。 |
| **企業研發支出** | 公司規模（$\text{sales}$） | 大企業的 R&D 投資波動絕對金額遠大於小企業。 |

### 1.3 處理異質變異數的兩大途徑

當資料存在異質變異數時，計量經濟學提供兩條截然不同的解決路線：

1. **加權最小平方法（Weighted Least Squares, WLS / FGLS）**：直接把異質變異數結構建模並消除，試圖同時**救回效率性（BLUE）與有效推論**。
2. **OLS 點估計 + 異質變異數穩健標準誤（Heteroskedasticity-Robust Standard Errors）**：保留原本的 OLS 係數估計值，僅修正標準誤與檢定統計量，以求**大樣本下的有效推論**（現代實證主流）。

> **直觀說明**  
> 異質變異數就像「測量不同體型動物體重的磅秤」：秤小老鼠時誤差只有幾公克，秤大象時誤差卻可能高達幾十公斤。誤差的絕對散佈程度跟著研究對象的規模（$X$）一起放大了。這個現象本身並不會讓你的磅秤平均起來秤歪（不偏性還在），但如果你仍假裝所有觀測值都有一樣的精準度（套用傳統標準誤公式），你算出來的誤差範圍就會失真。

---

## 2. 異質變異數的後果（Consequences of Heteroskedasticity）

當 **MLR.1–4 成立**、但 **MLR.5 被違反**（存在異質變異數）時，OLS 估計量會受到什麼影響？我們必須精準區分「哪些性質依然成立」與「哪些性質已經失效」：

| 統計性質 | 是否受異質變異數破壞？ | 理論依據與詳細說明 |
|:---|:---:|:---|
| **有限樣本不偏性**<br>$E[\hat{\beta}_j] = \beta_j$ | ❌ **不受影響（仍不偏）** | [[Unit5_多元線性迴歸估計整理]] Theorem 3.1 的證明只依賴 **MLR.1–4**，完全沒用到 MLR.5。 |
| **一致性**<br>$\text{plim}(\hat{\beta}_j) = \beta_j$ | ❌ **不受影響（仍一致）** | [[Unit7_OLS漸近理論整理]] Theorem 5.1 同樣只需 **MLR.1–4**（甚至只需 MLR.4'），大樣本下仍收斂至真值。 |
| **傳統變異數公式與標準誤**<br>$\widehat{\text{Var}}(\hat{\beta}_j \mid \mathbf{X}) = \frac{\hat{\sigma}^2}{SST_j(1-R_j^2)}$ | ✅ **嚴重有偏且不一致** | Theorem 3.2 與 Theorem 5.2 在推導時都把 $\text{Var}(u_i \mid \mathbf{X}) = \sigma^2$ 當成常數提出加總外；當 $\sigma_i^2$ 隨 $i$ 改變時，該簡化公式完全錯誤。 |
| **傳統 $t$、$F$ 檢定與信賴區間** | ✅ **全部失效（Invalid）** | 由於分母 $\text{se}(\hat{\beta}_j)$ 計算錯誤（分子 $\hat{\sigma}^2_{ur}$ 與分母結構亦不再符合 $F$ 分配前提），即使在大樣本下，傳統 $t$ 值、$F$ 值、$p$ 值與 CI 的型一錯誤率也都不再準確。 |
| **效率性（BLUE / 漸近效率）** | ✅ **失去最優性（無效率）** | 高斯-馬可夫定理（Theorem 3.4）仰賴 MLR.5。在異質變異數下，OLS 對噪音大與噪音小的樣本一視同仁，存在比 OLS 變異數更小的線性不偏估計量（即 WLS）。 |

### 為什麼會失去效率性？

OLS 最小化的是 $\sum_{i=1}^n (Y_i - \mathbf{X}_i'\boldsymbol{\beta})^2$，給予每一筆資料完全相同的權重 $1$。然而在異質變異數下，有些觀測值的雜訊極大（$\sigma_i^2$ 大，資訊含金量低），有些觀測值極為精確（$\sigma_i^2$ 小，資訊含金量高）。OLS 不分青紅皂白地平等對待它們，等於被高雜訊的資料點拖累了估計精度。

> **直觀說明**  
> 違反 MLR.5（異質變異數）的後果可以濃縮成兩句話：**「方向沒歪（不偏、一致），但尺規壞了（標準誤與檢定無效）、也沒有抓到最穩的估計法（不再是 BLUE）。」** 千萬不要把異質變異數和遺漏變數偏誤（OVB）搞混——OVB 會讓估計係數本身系統性歪掉；異質變異數不會讓係數歪掉，它破壞的是你對「係數有多準」的評估能力。

---

## 3. WLS 方法：已知異質變異數形式（Weighted Least Squares）

如果我們事先知道誤差變異數隨著解釋變數變化的精確函數形式，就可以透過**變數除權轉換**，把一個「異質變異數模型」直接轉變成「同質變異數模型」。

### 3.1 模型設定與轉換推導

假設母體滿足 MLR.1–4，且異質變異數的形式 $h(\mathbf{X}_i)$ 為**已知的正函數**：

$$\text{Var}(u_i \mid X_{i1}, \dots, X_{ik}) = \sigma^2 \cdot h(X_{i1}, \dots, X_{ik}) \equiv \sigma^2 h_i, \qquad h_i > 0$$

其中 $h_i$ 為已知的個體權重因子，而常數 $\sigma^2$ 仍可未知。

#### 步驟 1：將原方程式兩邊同除以 $\sqrt{h_i}$

從原模型出發：

$$Y_i = \beta_0 + \beta_1 X_{i1} + \beta_2 X_{i2} + \cdots + \beta_k X_{ik} + u_i$$

兩邊同除以 $\sqrt{h_i}$：

$$\underbrace{\frac{Y_i}{\sqrt{h_i}}}_{\equiv Y_i^*} = \beta_0 \underbrace{\frac{1}{\sqrt{h_i}}}_{\equiv X_{i0}^*} + \beta_1 \underbrace{\frac{X_{i1}}{\sqrt{h_i}}}_{\equiv X_{i1}^*} + \cdots + \beta_k \underbrace{\frac{X_{ik}}{\sqrt{h_i}}}_{\equiv X_{ik}^*} + \underbrace{\frac{u_i}{\sqrt{h_i}}}_{\equiv u_i^*}$$

記為轉換後的迴歸模型：

$$Y_i^* = \beta_0 X_{i0}^* + \beta_1 X_{i1}^* + \cdots + \beta_k X_{ik}^* + u_i^*$$

> ⚠️ **實務關鍵細節**：原本的截距項 $1$ 被除以 $\sqrt{h_i}$ 後，變成了新的解釋變數 $X_{i0}^* = 1/\sqrt{h_i}$，而這個轉換後的模型本身**沒有常數截距項**！原本的 $\beta_0$ 現在是變數 $X_{i0}^*$ 的斜率係數。

#### 步驟 2：驗證轉換後誤差項 $u_i^*$ 滿足 MLR.4 與 MLR.5

給定所有解釋變數 $\mathbf{X}_i = (X_{i1}, \dots, X_{ik})$，因為 $h_i = h(\mathbf{X}_i)$ 完全是 $\mathbf{X}_i$ 的函數，在條件於 $\mathbf{X}_i$ 下可視為常數：

1. **驗證外生性（MLR.4）**：
   $$E[u_i^* \mid \mathbf{X}_i] = E\!\left[\frac{u_i}{\sqrt{h_i}} \;\middle|\; \mathbf{X}_i\right] = \frac{1}{\sqrt{h_i}} E[u_i \mid \mathbf{X}_i] = \frac{1}{\sqrt{h_i}} \cdot 0 = 0$$
   進一步可推出 $E[u_i^* \mid X_{i0}^*, X_{i1}^*, \dots, X_{ik}^*] = 0$（因所有 $X_{ij}^*$ 皆由 $\mathbf{X}_i$ 決定）。

2. **驗證同質變異數（MLR.5）**：
   $$\text{Var}(u_i^* \mid \mathbf{X}_i) = \text{Var}\!\left(\frac{u_i}{\sqrt{h_i}} \;\middle|\; \mathbf{X}_i\right) = \frac{1}{(\sqrt{h_i})^2} \text{Var}(u_i \mid \mathbf{X}_i) = \frac{\sigma^2 h_i}{h_i} = \sigma^2$$

變異數中討厭的 $h_i$ 完美消掉了，轉換後誤差項的條件變異數變回**純粹常數 $\sigma^2$**！

#### 步驟 3：以最小化角度看 WLS 權重

對轉換後的變數 $(Y_i^*, X_{i0}^*, \dots, X_{ik}^*)$ 執行**不含截距的 OLS 迴歸**，最小化的目標函數為：

$$\min_{b_0, b_1, \dots, b_k} \sum_{i=1}^n (u_i^*)^2 = \sum_{i=1}^n \left(\frac{Y_i - b_0 - b_1 X_{i1} - \cdots - b_k X_{ik}}{\sqrt{h_i}}\right)^2 = \sum_{i=1}^n \frac{1}{h_i}\left(Y_i - b_0 - b_1 X_{i1} - \cdots - b_k X_{ik}\right)^2$$

這正是為何稱之為**加權最小平方法（Weighted Least Squares, WLS）**——它對第 $i$ 筆觀測值的平方殘差賦予權重 $w_i = 1/h_i$：
- 誤差變異數大（$h_i$ 大、雜訊多）的樣本，獲得**較小的權重** $1/h_i$。
- 誤差變異數小（$h_i$ 小、訊號乾淨）的樣本，獲得**較大的權重** $1/h_i$。

#### 結論

由於轉換後的模型完整滿足 **MLR.1–5**（若原誤差為常態則連 MLR.6 也成立），WLS 估計量 $\hat{\boldsymbol{\beta}}_{WLS}$ 具有以下性質：
- **不偏（Unbiased）**
- **一致（Consistent）**
- **有效率（BLUE / 最有效線性不偏估計量）**，且可用傳統的標準誤、$t$ 檢定與 $F$ 檢定！

> **直觀說明**  
> 想像你是評審，要根據 100 位目擊者的證詞推算車禍發生時間，但其中視力模糊的人（$h_i$ 大）誤差很大、視力極佳的人（$h_i$ 小）誤差很小。OLS 傻傻地取大家平均；WLS 則是聰明地按照「精準度（變異數倒數 $1/h_i$）」來加權——多聽眼力好的人說話、少採信模糊的猜測，把所有樣本重新縮放到同一把精準度尺規上，自然就得到了最穩定精準的估計！

---

## 4. WLS 未知形式：可行一般化最小平方法（FGLS）

實務上，我們很少事先知道 $h(\mathbf{X}_i)$ 的精確函數。若不知道 $h(\mathbf{X}_i)$，就必須先利用資料估計出 $\hat{h}_i$，再套用 WLS——這種兩階段以上的估計程序稱為**可行一般化最小平方法（Feasible Generalized Least Squares, FGLS）**。

### 4.1 參數化異質變異數模型

為了確保估計出的變異數函數永遠為正值，一個非常彈性且常見的指數設定為：

$$\text{Var}(u \mid \mathbf{X}) = E[u^2 \mid \mathbf{X}] = \sigma^2 \underbrace{\exp(\delta_0 + \delta_1 X_1 + \cdots + \delta_k X_k)}_{= \, h(X_1, \dots, X_k)}$$

#### 推導對數殘差平方迴歸方程式

**步驟 1：引入乘積型隨機干擾 $\nu$**

將隨機平方誤差 $u^2$ 寫成其條件期望值乘上一個正的隨機誤差 $\nu$：

$$u^2 = \sigma^2 \exp(\delta_0 + \delta_1 X_1 + \cdots + \delta_k X_k) \cdot \nu$$

其中假設 $\nu$ 與 $(X_1, \dots, X_k)$ 獨立（$\nu \perp\!\!\!\perp \mathbf{X}$），且為滿足 $E[u^2 \mid \mathbf{X}] = \sigma^2 \exp(\dots)$，必須有 $E[\nu \mid \mathbf{X}] = 1$（且 $\nu > 0$）。

**步驟 2：兩邊取自然對數**

$$\log(u^2) = \log(\sigma^2) + \delta_0 + \delta_1 X_1 + \cdots + \delta_k X_k + \log(\nu)$$

重新定義常數項與誤差項：

$$\log(u^2) = \underbrace{\big(\log(\sigma^2) + \delta_0\big)}_{\equiv \alpha_0} + \delta_1 X_1 + \cdots + \delta_k X_k + \underbrace{\log(\nu)}_{\equiv e}$$

**步驟 3：檢查新誤差項 $e = \log(\nu)$ 的條件期望**

由於 $\nu \perp\!\!\!\perp (X_1, \dots, X_k)$，故 $e = \log(\nu)$ 也與 $(X_1, \dots, X_k)$ 獨立，因此：

$$E[e \mid X_1, \dots, X_k] = E[\log(\nu) \mid X_1, \dots, X_k] = E[\log(\nu)] = \text{常數}$$

> 💡 **細節補充**：由 Jensen 不等式，因 $\log(\cdot)$ 為嚴格凹函數，$E[\log(\nu)] < \log(E[\nu]) = \log(1) = 0$，這個非零常數只會被截距 $\alpha_0$ 吸收，不會影響斜率參數 $\delta_1, \dots, \delta_k$ 的一致估計；而且整個 $\hat{h}_i$ 若差一個常數倍數，在 WLS 權重比值中會自動抵消，完全不影響 $\hat{\boldsymbol{\beta}}_{FGLS}$！

### 4.2 FGLS 三步驟演算法

因為真實誤差 $u_i$ 不可觀測，實作上以第一階段 OLS 殘差 $\hat{u}_i$ 取代 $u_i$：

1. **Step 1（初始 OLS 取得殘差）**：對 $Y$ 對 $X_1, \dots, X_k$ 跑 OLS 迴歸，儲存殘差 $\hat{u}_i$（$i = 1, \dots, n$）。
2. **Step 2（估計異質變異數函數）**：跑 OLS 輔助迴歸：
   $$\log(\hat{u}_i^2) = \alpha_0 + \delta_1 X_{i1} + \cdots + \delta_k X_{ik} + e_i$$
   取得配適值並取指數還原，得到估計的變異數權重因子：
   $$\hat{h}_i = \exp(\hat{\alpha}_0 + \hat{\delta}_1 X_{i1} + \cdots + \hat{\delta}_k X_{ik})$$
3. **Step 3（執行 WLS）**：以 $1/\sqrt{\hat{h}_i}$ 作為權重因子，執行不含截距的 OLS 迴歸：
   $$\frac{Y_i}{\sqrt{\hat{h}_i}} = \beta_0 \frac{1}{\sqrt{\hat{h}_i}} + \beta_1 \frac{X_{i1}}{\sqrt{\hat{h}_i}} + \cdots + \beta_k \frac{X_{ik}}{\sqrt{\hat{h}_i}} + \frac{u_i}{\sqrt{\hat{h}_i}}$$

### 4.3 關鍵思考：如果變異數模型 $h(\mathbf{X})$ 設定錯誤怎麼辦？

講義第 7 頁特別提出一個核心問題：**若變異數函數設定錯誤（Misspecified），對 FGLS / WLS 的一致性、效率性與推論有效性有何影響？**

| 評估維度 | 當 $h(\mathbf{X})$ **設定正確** | 當 $h(\mathbf{X})$ **設定錯誤（Misspecified）** |
|:---|:---|:---|
| **一致性（Consistency）** | ✅ **一致**（$\hat{\boldsymbol{\beta}}_{FGLS} \xrightarrow{p} \boldsymbol{\beta}$） | ✅ **依然一致！**（前提：原模型滿足 MLR.1–4，且 $\hat{h}_i > 0$ 只依賴 $\mathbf{X}_i$）。因為只要 MLR.4 成立，對任何 $\mathbf{X}$ 的函數權重 $1/\sqrt{h(\mathbf{X}_i)}$，都有 $E[u_i / \sqrt{h(\mathbf{X}_i)} \mid \mathbf{X}_i] = 0$。<br>*(註：FGLS 因 $\hat{h}_i$ 用了全樣本 $\hat{u}_i$，有限樣本下通常不再嚴格不偏，但大樣本仍一致。)* |
| **效率性（Efficiency）** | ✅ **漸近有效率（與真實 WLS 同為最優）** | ❌ **不再有效率**（失去最優性；若權重猜得很離譜，變異數甚至可能比直接做 OLS 還大）。 |
| **傳統推論（標準誤、$t/F$ 檢定）** | ✅ **大樣本有效** | ❌ **無效（Invalid）！** 因為加權後的誤差 $u_i / \sqrt{\hat{h}_i}$ 的變異數 $\sigma^2(\mathbf{X}_i) / \hat{h}_i$ 仍不是常數，殘餘異質變異數依然存在。 |

> 💡 **實務啟示**：即使做了 WLS 或 FGLS，為了防止自己猜的變異數函數 $h(\mathbf{X})$ 不夠準確，實務上做完 WLS 之後**仍然建議搭配異質變異數穩健標準誤**！

> **直觀說明**  
> FGLS 就像「先拿普通磅秤秤過一次，觀察誤差大概怎麼隨體重變大，再據此校準出新的加權磅秤」。就算你猜的校準曲線不夠完美（變異數模型設錯），只要你的加權只看外貌特徵（$X$）而不偷看結果誤差（$u$），大樣本下秤出來的重心還是對的（依然一致）；但因為沒完美消除雜訊變化，精度可能不比理想情況好，而且不能直接假裝殘餘誤差已經完全同質，所以檢定時還是要開穩健標準誤才保險。

---

## 5. 現代主流方法：OLS + 異質變異數穩健標準誤（White SE）

由於實務上很難保證 FGLS 的變異數模型一定設定正確，且 OLS 本身在 MLR.1–4 下就已經具備「不偏性」與「一致性」，現代應用計量經濟學最主流的做法是：**直接保留 OLS 點估計值 $\hat{\beta}_j$，但把分母換成能容忍任何未知異質變異數的「穩健標準誤」**。

### 5.1 異質變異數下的真實抽樣變異數推導（SLR 為例）

考慮簡單線性迴歸模型，假設 **SLR.1–4 成立（但不假設 SLR.5）**，令條件變異數為未知的個體特定常數：

$$\text{Var}(u_i \mid X_i) \equiv \sigma^2(X_i) \equiv \sigma_i^2 \quad (\text{未知，隨 } i \text{ 改變})$$

#### 步驟 1：寫出 $\hat{\beta}_1$ 的抽樣誤差分解

由 [[Unit4_簡單線性迴歸整理]] 的推導（代入 $Y_i = \beta_0 + \beta_1 X_i + u_i$）：

$$\hat{\beta}_1 = \beta_1 + \frac{\sum_{i=1}^n (X_i - \bar{X}) u_i}{\sum_{i=1}^n (X_i - \bar{X})^2} = \beta_1 + \sum_{i=1}^n w_i u_i, \qquad \text{其中 } w_i \equiv \frac{X_i - \bar{X}}{\sum_{m=1}^n (X_m - \bar{X})^2}$$

#### 步驟 2：條件於 $\mathbf{X}$ 取變異數

在給定所有自變數 $\mathbf{X} = (X_1, \dots, X_n)'$ 的條件下，$\beta_1$ 與權重 $w_i$ 皆為常數：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \text{Var}\!\left(\beta_1 + \sum_{i=1}^n w_i u_i \;\middle|\; \mathbf{X}\right) = \text{Var}\!\left(\sum_{i=1}^n w_i u_i \;\middle|\; \mathbf{X}\right)$$

由 SLR.2（隨機抽樣），不同觀測值間誤差互相獨立，故對所有 $i \neq m$ 有 $\text{Cov}(u_i, u_m \mid \mathbf{X}) = 0$，所有交叉項為 0：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \sum_{i=1}^n w_i^2 \,\text{Var}(u_i \mid \mathbf{X})$$

#### 步驟 3：代入 $\text{Var}(u_i \mid \mathbf{X}) = \sigma_i^2$

將 $\text{Var}(u_i \mid \mathbf{X}) = \sigma_i^2$（**注意：因為 $\sigma_i^2$ 隨 $i$ 變動，不能像在 SLR.5 下提出加總符號外！**）與 $w_i$ 代入：

$$\boxed{\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sum_{i=1}^n (X_i - \bar{X})^2 \sigma_i^2}{\left(\sum_{i=1}^n (X_i - \bar{X})^2\right)^2}}$$

#### 步驟 4：驗證退化回 SLR.5 傳統公式

當同質變異數假設 SLR.5 成立時（即 $\sigma_i^2 = \sigma^2$ 對所有 $i$ 皆同）：

$$\text{Var}(\hat{\beta}_1 \mid \mathbf{X}) \overset{\text{SLR.5}}{=} \frac{\sigma^2 \sum_{i=1}^n (X_i - \bar{X})^2}{\left(\sum_{i=1}^n (X_i - \bar{X})^2\right)^2} = \frac{\sigma^2}{\sum_{i=1}^n (X_i - \bar{X})^2} = \frac{\sigma^2}{SST_X}$$

可見傳統公式只是 $\sigma_i^2 \equiv \sigma^2$ 時的特例！

### 5.2 White (1980) 異質變異數一致估計量（HC0）

真實的 $\sigma_i^2 = E[u_i^2 \mid X_i]$ 是未知的。**Halbert White (1980)** 提出了一個天才而簡潔的解法：直接用每筆樣本的**殘差平方 $\hat{u}_i^2$** 去替換未知的 $\sigma_i^2$：

$$\widehat{\text{Var}}_{HC0}(\hat{\beta}_1 \mid \mathbf{X}) = \frac{\sum_{i=1}^n (X_i - \bar{X})^2 \hat{u}_i^2}{\left(\sum_{i=1}^n (X_i - \bar{X})^2\right)^2}$$

推廣至多元線性迴歸（MLR），只需把 $(X_i - \bar{X})$ 替換為 [[Unit5_多元線性迴歸估計整理]] 中的 Partialling-out 殘差 $\hat{r}_{ij}$（即 $X_j$ 對其餘自變數迴歸的殘差）：

$$\widehat{\text{Var}}_{HC0}(\hat{\beta}_j \mid \mathbf{X}) = \frac{\sum_{i=1}^n \hat{r}_{ij}^2 \hat{u}_i^2}{\left(\sum_{i=1}^n \hat{r}_{ij}^2\right)^2} = \frac{\sum_{i=1}^n \hat{r}_{ij}^2 \hat{u}_i^2}{\big(SST_j(1 - R_j^2)\big)^2}$$

取平方根即為**異質變異數一致標準誤（Heteroskedasticity-Consistent Standard Error, HC SE）**，亦常稱為 **White 標準誤**、**Eicker-White 標準誤**或 **穩健標準誤（Robust Standard Error）**：

$$\text{se}_{HC0}(\hat{\beta}_j) = \sqrt{\widehat{\text{Var}}_{HC0}(\hat{\beta}_j \mid \mathbf{X})}$$

#### 為什麼只有一筆 $\hat{u}_i^2$ 就能代替 $\sigma_i^2$？這不是只有一個樣本嗎？

這是一個極常被問到的深刻問題！單看個別觀測值 $i$，$\hat{u}_i^2$ 確實**不是** $\sigma_i^2$ 的一致估計量（自由度只有 1）；然而，White 估計量需要的不是估準每一個 $\sigma_i^2$，而是要估準**分子的加權平均**！乘上 $n$ 之後看大樣本收斂（類似 [[Unit7_OLS漸近理論整理]] CLT 的分子變異數）：

$$\frac{1}{n}\sum_{i=1}^n (X_i - \bar{X})^2 \hat{u}_i^2 \xrightarrow{p} E\big[(X - \mu_X)^2 u^2\big] = E\Big[(X - \mu_X)^2 \underbrace{E[u^2 \mid X]}_{=\, \sigma^2(X)}\Big]$$

由弱大數法則（WLLN），隨機雜訊在大量加總平均後互相抵消，整個**平均和**會一致收斂到正確的母體漸近變異數分子！這也解釋了為何 White 穩健標準誤**只在大樣本（$n \to \infty$）下才有理論正當性**。

#### 實務特性與有限樣本修正（HC0 vs HC1, HC2, HC3）

- **實務常見現象**：穩健標準誤通常比傳統未調整的標準誤**更大**（特別當高變異的誤差剛好出現在遠離平均的極端 $X_i$ 上時），但理論上也可能更小。
- **HC0 的小樣本偏差**：在有限樣本下，OLS 為了最小化 $\sum \hat{u}_i^2$ 會刻意把殘差壓得比真實誤差 $u_i$ 更小（尤其是高槓桿點 $h_{ii}$ 較大的樣本），導致 **HC0 經常低估真實標準誤**，造成信賴區間過窄與 $t$ 檢定過度拒絕（Over-rejection）。
- **有限樣本修正版本**：

| 版本 | 修正公式（在分子或每項對 $\hat{u}_i^2$ 的調整） | 說明 |
|:---|:---|:---|
| **HC0** | 直接使用 $\hat{u}_i^2$ | White (1980) 原始版本，小樣本易低估 SE |
| **HC1** | 乘以自由度修正 $\frac{n}{n - k - 1}$ | Stata `robust` 指令的預設值，做全局自由度調整 |
| **HC2** | 以 $\frac{\hat{u}_i^2}{1 - h_{ii}}$ 取代 $\hat{u}_i^2$ | 針對每筆資料的槓桿值（Leverage）$h_{ii}$ 做個別修正 |
| **HC3** | 以 $\frac{\hat{u}_i^2}{(1 - h_{ii})^2}$ 取代 $\hat{u}_i^2$ | 較保守的小樣本修正（近似 Jackknife），R `sandwich` 套件現代推薦預設值 |

其中 HC0、HC1、HC2、HC3 四者在**大樣本下漸近等價**（因為 $n/(n-k-1) \to 1$ 且 $h_{ii} \to 0$）。

> **直觀說明**  
> White 的絕妙點子就像「不求猜中每個人體重誤差的精確規律，直接拿每個人這次測量的平方偏差 $\hat{u}_i^2$ 去代表他自己的波動大小，然後全部加權平均」。單獨看一個人的 $\hat{u}_i^2$ 當然不準，但把成千上百人的「$(X_i - \bar{X})^2 \hat{u}_i^2$」平均起來後，個別的誤差會互相抵消，總體算出來的斜率波動幅度竟然剛剛好精準收斂到真值！這種不需任何額外假設、以不變應萬變的強韌性，使它成為過去四十年來經濟學界引用率最高的計量工具之一。

---

## 6. 異質變異數穩健的 $t$ 檢定與 Wald 檢定

換上穩健標準誤之後，單一係數與聯合限制的假設檢定也必須隨之調整：

### 6.1 異質變異數穩健 $t$ 統計量（Heteroskedasticity-Robust $t$ Statistic）

檢定單一限制 $H_0: \beta_j = c$ 時：

| 比較項目 | 傳統 $t$ 統計量 | 穩健 $t$ 統計量（Robust $t$） |
|:---|:---|:---|
| **公式** | $t_{\text{usual}} = \dfrac{\hat{\beta}_j - c}{\text{unadjusted se}(\hat{\beta}_j)}$ | $t_{\text{robust}} = \dfrac{\hat{\beta}_j - c}{\text{robust se}(\hat{\beta}_j)}$ |
| **所需假設** | MLR.1–6（有限樣本）／ MLR.1–5（大樣本） | **MLR.1–4**（完全不需 MLR.5 與 MLR.6） |
| **抽樣分配** | 精確服從 $t_{n-k-1}$（MLR.1–6） | **$\not\sim t_{n-k-1}$**；大樣本下 **$t_{\text{robust}} \xrightarrow{d} N(0, 1)$** |

注意：由於穩健標準誤只在大樣本漸近有效，穩健 $t$ 統計量即使在誤差呈常態分配時，在有限樣本下也**不服從**精確的 $t_{n-k-1}$ 分配，而是依分配收斂到 $N(0, 1)$（實務上軟體仍常比照 [[Unit7_OLS漸近理論整理]] 的保守慣例以 $t_{n-k-1}$ 近似求 $p$ 值）。

### 6.2 異質變異數穩健 Wald 檢定（取代傳統 $F$ 檢定）

在檢定 $q$ 個多重線性限制（如 $H_0: \beta_j = 0, \forall j \in S$）時：

- **傳統 $F$ 檢定失效**：傳統基於 $SSR_r$ 與 $SSR_{ur}$ 的公式 $F = \frac{(SSR_r - SSR_{ur})/q}{SSR_{ur}/(n-k-1)}$ 依賴同質變異數假設（MLR.5），在異質變異數下不再服從 $F_{q, n-k-1}$ 或 $\chi^2_q/q$。
- **穩健 Wald 檢定（Heteroskedasticity-Robust Wald Test）**：需利用矩陣代數構建共變異數矩陣的穩健版本（夾心估計量 Sandwich Estimator），其檢定統計量在大樣本下服從卡方分配：

$$\text{Wald statistic} \xrightarrow{d} \chi^2_q \quad (\text{在 MLR.1–4 與 } H_0 \text{ 下})$$

- **與同質變異數下 $F$ 檢定的連結**：當誤差確實同質變異（MLR.5 成立）時，以傳統共變異數矩陣算出的 Wald 統計量除以限制個數 $q$，恰好等於傳統 $F$ 統計量：

$$F\text{ statistic} = \frac{\text{Wald statistic}}{q} \quad (\text{同質變異數下})$$

許多計量軟體會直接報告 $W/q$（稱為穩健 $F$ 統計量），並與 $F_{q, n-k-1}$ 分位數比較，其漸近行為與 $W$ 對照 $\chi^2_q$ 一致。

> **直觀說明**  
> 當磅秤的誤差不再處處相同時，不僅單一係數的 $t$ 檢定要換上穩健的尺（Robust SE），同時檢定好幾個係數的 $F$ 檢定也得跟著升級成「穩健版 Wald 檢定」。雖然多變數聯合檢定需要用到矩陣夾心公式，但好消息是現代統計軟體（R、Stata、Python）只需一個參數就能自動算好，我們只要記住**千萬不能在有異質變異數時直接拿未調整的 $SSR$ 去算傳統 $F$ 檢定**！

---

## 7. 方法比較與總結核心架構圖

### WLS / FGLS vs. OLS + 穩健標準誤全面比較

| 比較項目 | OLS + 傳統 SE | WLS（已知 $h_i$） | FGLS（估計 $\hat{h}_i$） | OLS + 穩健 SE（White） |
|:---|:---:|:---:|:---:|:---:|
| **核心假設** | MLR.1–5 | MLR.1–4 + 已知 $h_i$ | MLR.1–4 + 假設 $h(\mathbf{X})$ 形式 | **僅需 MLR.1–4** |
| **點估計量** | $\hat{\boldsymbol{\beta}}_{OLS}$ | $\hat{\boldsymbol{\beta}}_{WLS}$ | $\hat{\boldsymbol{\beta}}_{FGLS}$ | $\hat{\boldsymbol{\beta}}_{OLS}$ |
| **不偏性 / 一致性** | 不偏且一致 | 不偏且一致 | 漸近一致（有限樣本未必不偏） | 不偏且一致 |
| **效率性（變異數最小）** | ❌（非 BLUE） | ✅（BLUE） | ✅（若 $h$ 設定正確則漸近最優） | ❌（仍維持 OLS 變異數） |
| **若 $h(\mathbf{X})$ 設錯的風險** | — | 效率喪失、標準誤無效 | 仍一致，但無效率且傳統 SE 無效 | **完全無設定錯誤風險** |
| **推論適用條件** | 在異質變異下**無效** | 有效（若已知真實 $h_i$） | 設對才有效（建議仍搭穩健 SE） | **大樣本下保證有效** |
| **實務推薦度** | ❌（勿在異質變異下使用） | 理論基準 / 特定分組均值資料 | 當極度在乎估計精度且資料量大時 | ⭐ **現代實證首選標準配備** |

### ASCII 知識架構圖

```
                    ┌──────────────────────────────────────────┐
                    │   違反 MLR.5：條件異質變異數（HSK）       │
                    │       Var(u | X) = σ²(X) ≠ 常數          │
                    └────────────────────┬─────────────────────┘
                                         │
             ┌───────────────────────────┴───────────────────────────┐
             ▼                                                       ▼
  ┌─────────────────────┐                                 ┌─────────────────────┐
  │  保留下來的性質      │                                 │  被破壞的性質        │
  │ (只需 MLR.1–4)      │                                 │ (依賴 MLR.5)        │
  │ • OLS 不偏性        │                                 │ • 傳統 SE 有偏/不一致│
  │ • OLS 一致性        │                                 │ • 傳統 t, F, CI 失效 │
  └─────────────────────┘                                 │ • OLS 不再是 BLUE   │
                                                          └──────────┬──────────┘
                                                                     │
                             ┌───────────────────────────────────────┴───────────────────────────────────────┐
                             ▼                                                                               ▼
               ┌───────────────────────────┐                                                   ┌───────────────────────────┐
               │ 途徑 A：WLS / FGLS        │                                                   │ 途徑 B：現代主流方法       │
               │ (重塑模型消除異質變異數)  │                                                   │ (保留 OLS + 修正推論工具) │
               └─────────────┬─────────────┘                                                   └─────────────┬─────────────┘
                             │                                                                               │
             ┌───────────────┴───────────────┐                                               ┌───────────────┴───────────────┐
             ▼                               ▼                                               ▼                               ▼
  ┌────────────────────┐          ┌────────────────────┐                          ┌────────────────────┐          ┌────────────────────┐
  │ 已知 h_i：WLS      │          │ 未知 h_i：FGLS     │                          │ White 穩健標準誤   │          │ 穩健檢定統計量     │
  │ 同除以 √h_i (無截距)│          │ 1. OLS 求殘差 û_i  │                          │ 用 û_i² 代替 σ_i²  │          │ • Robust t →ᵈ N(0,1)│
  │ 恢復 MLR.1–5       │          │ 2. 回歸 log(û_i²)  │                          │ HC0 與小樣本調整   │          │ • Robust Wald →ᵈ χ²_q│
  │ → 不偏且 BLUE      │          │ 3. 以 1/√ĥ_i 做 WLS │                          │ HC1, HC2, HC3      │          │ (取代傳統 F 檢定)   │
  └────────────────────┘          │ (設錯仍一致但 SE 錯)│                          └────────────────────┘          └────────────────────┘
                                  └────────────────────┘
```

### 跨單元知識橋接

| 前置單元概念 | Unit 8 的延伸與修正 |
|:---|:---|
| [[Unit5_多元線性迴歸估計整理]] MLR.5 與 Gauss-Markov 定理 | 明確解析當 MLR.5 失效時，Theorem 3.1 不偏性仍在，但 Theorem 3.2 與 Theorem 3.4 失效，並由 WLS 示範如何透過加權恢復 BLUE。 |
| [[Unit6_多元迴歸推論整理]] 傳統 $t$、$F$ 檢定與 CI | 揭示傳統 $t$、$F$ 檢定在異質變異下無效的原因，並介紹穩健 $t$ 檢定與穩健 Wald 檢定作為替代方案。 |
| [[Unit7_OLS漸近理論整理]] WLLN 與 CLT | 解釋為何僅用單筆殘差平方 $\hat{u}_i^2$ 就能構成一致的 White 穩健變異數估計量（靠加權和的 WLLN 與 CLT），以及為何穩健推論依賴大樣本。 |
