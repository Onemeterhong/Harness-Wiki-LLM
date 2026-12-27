---
tags:
  - 計量經濟學
  - 數理統計
  - Unit3
aliases:
  - 數理統計基礎
  - 估計量
  - 假設檢定
up: "[[計量經濟學索引]]"
related: "[[Unit2_機率基礎概念整理]]"
---

# Unit 3：數理統計基礎概念整理

> **來源**：Introductory Econometrics I — Unit 3: Review of Fundamentals of Mathematical Statistics  
> Instructor: Jen-Che Liao｜National Chengchi University｜Sep 24, 2026  
> 參考教材：Wooldridge Math Refresher C

---

## 目錄

1. [母體、參數與隨機抽樣](#1-母體參數與隨機抽樣)
2. [統計量、估計量與估計值](#2-統計量估計量與估計值)
3. [估計量的有限樣本性質](#3-估計量的有限樣本性質)
4. [MSE 與偏差—變異數權衡](#4-mse-與偏差變異數權衡)
5. [估計量的漸近性質：一致性與 LLN](#5-估計量的漸近性質一致性與-lln)
6. [漸近常態性與 CLT](#6-漸近常態性與-clt)
7. [無偏性 vs. 一致性的差異](#7-無偏性-vs-一致性的差異)
8. [統計推論的基本概念](#8-統計推論的基本概念)
9. [信賴區間](#9-信賴區間)
10. [假設檢定](#10-假設檢定)
11. [p 值](#11-p-值)
12. [統計顯著性 vs. 實質顯著性](#12-統計顯著性-vs-實質顯著性)
13. [整體流程串接](#13-整體流程串接)

---

## 1. 母體、參數與隨機抽樣

### 核心概念

| 術語 | 定義 |
|------|------|
| **母體（Population）** | 研究目標的全體，如全美國的工作成年人 |
| **參數（Parameter）** | 描述母體特徵的未知常數，如 $\mu$、$\sigma^2$ |
| **隨機樣本（Random Sample）** | $Y_1, Y_2, \ldots, Y_n \overset{i.i.d.}{\sim} f(y; \theta)$ |
| **數據（Data）** | 隨機樣本的一組實現值 $(y_1, y_2, \ldots, y_n)$ |

### i.i.d. 的兩個條件

1. **Independent（獨立）**：每個觀測值不互相影響
2. **Identically Distributed（同分配）**：每個觀測值來自同一母體分配

### 直觀說明

> 把母體想成一個裝了無數球的大箱子，每顆球寫有一個數字。「參數」是描述這箱球的某個真實特性（如平均數）。「隨機抽樣」是每次從箱子裡**獨立、均等地**抽出 $n$ 顆球，而我們看到的數字就是「數據」。

---

## 2. 統計量、估計量與估計值

### 三者定義對比

| | **統計量（Statistic）** | **估計量（Estimator）** | **估計值（Estimate）** |
|--|---|---|---|
| 本質 | 隨機樣本的**函數**，是**隨機變數** | 以估計特定參數為目的的統計量 | 把估計量代入實際數據後得到的**具體數字** |
| 符號 | $W = h(Y_1, \ldots, Y_n)$ | $\hat{\theta}$ | $\hat{\theta} = 1.73$ |
| 範例 | 樣本平均 $\bar{Y}$ | $\bar{Y}$ 是 $\mu$ 的估計量 | $\bar{y} = 3.2$ |

### 最常用的兩個統計量

**樣本平均（Sample Mean）**：

$$\bar{Y} = \frac{1}{n}\sum_{i=1}^n Y_i$$

**樣本變異數（Sample Variance）**：

$$S^2 = \frac{1}{n-1}\sum_{i=1}^n (Y_i - \bar{Y})^2$$

> **為什麼分母是 $n-1$？**  
> 因為計算 $S^2$ 時，我們用 $\bar{Y}$ 取代了未知的 $\mu$，損失了一個自由度。用 $n-1$ 可以確保 $S^2$ 是 $\sigma^2$ 的**無偏估計量**（見下方推導）。

---

## 3. 估計量的有限樣本性質

### 無偏性（Unbiasedness）

$$E[\hat{\theta}] = \theta \quad \Leftrightarrow \quad \hat{\theta} \text{ 是無偏的}$$

$$\text{Bias}[\hat{\theta}] = E[\hat{\theta}] - \theta$$

**直觀**：估計量在無數次重複抽樣下，**平均**會打中真實參數 $\theta$。

---

#### 推導：$\bar{Y}$ 是 $\mu$ 的無偏估計量

$$E[\bar{Y}] = E\!\left[\frac{1}{n}\sum_{i=1}^n Y_i\right] = \frac{1}{n}\sum_{i=1}^n E[Y_i] \overset{i.d.}{=} \frac{1}{n}\sum_{i=1}^n \mu = \frac{1}{n} \cdot n\mu = \mu \checkmark$$

> **逐步說明**：
> 1. 期望值可以穿過常數 $\frac{1}{n}$（線性性質）
> 2. 期望值可以穿過求和（線性性質）
> 3. 因為同分配（i.d.），每個 $E[Y_i] = \mu$
> 4. $n$ 個 $\mu$ 相加再除以 $n$，得到 $\mu$

---

#### 推導：$S^2$ 是 $\sigma^2$ 的無偏估計量

目標：證明 $E[S^2] = \sigma^2$。

$$\sum_{i=1}^n (Y_i - \bar{Y})^2 = \sum_{i=1}^n Y_i^2 - n\bar{Y}^2$$

$$E\!\left[\sum_{i=1}^n Y_i^2\right] = n(\sigma^2 + \mu^2), \quad E[n\bar{Y}^2] = n\left(\frac{\sigma^2}{n} + \mu^2\right) = \sigma^2 + n\mu^2$$

$$E\!\left[\sum_{i=1}^n (Y_i - \bar{Y})^2\right] = n(\sigma^2 + \mu^2) - (\sigma^2 + n\mu^2) = (n-1)\sigma^2$$

$$\therefore E[S^2] = E\!\left[\frac{1}{n-1}\sum_{i=1}^n (Y_i - \bar{Y})^2\right] = \frac{(n-1)\sigma^2}{n-1} = \sigma^2 \checkmark$$

> **直觀說明**：$\sum(Y_i - \bar{Y})^2$ 的期望值只有 $(n-1)\sigma^2$ 而非 $n\sigma^2$，是因為用 $\bar{Y}$ 估計 $\mu$ 導致「少算了一份」。除以 $(n-1)$ 正好補回這份損失。

---

### 效率性（Efficiency）

若 $\hat{\theta}_1$ 和 $\hat{\theta}_2$ 都是 $\theta$ 的**無偏**估計量：

$$\hat{\theta}_1 \text{ 比 } \hat{\theta}_2 \text{ 更有效} \iff \text{Var}(\hat{\theta}_1) \le \text{Var}(\hat{\theta}_2)$$

**直觀**：在都「瞄準正確目標」（無偏）的前提下，哪個估計量的**散布範圍更小**，哪個就更好。

#### 推導：$\bar{Y}$ 的抽樣變異數

$$\text{Var}(\bar{Y}) = \text{Var}\!\left(\frac{1}{n}\sum_{i=1}^n Y_i\right) \overset{i.i.d.}{=} \frac{1}{n^2}\sum_{i=1}^n \text{Var}(Y_i) = \frac{1}{n^2} \cdot n\sigma^2 = \frac{\sigma^2}{n}$$

> **關鍵觀察**：$\text{Var}(\bar{Y}) = \sigma^2/n$ 隨著 $n$ 增大而**縮小**，這是好估計量的核心特徵。
>
> 相比之下，$\text{Var}(Y_1) = \sigma^2$，比 $\text{Var}(\bar{Y})$ 大了 $n$ 倍！

---

## 4. MSE 與偏差—變異數權衡

### 均方誤差（Mean Squared Error, MSE）

$$\text{MSE}(\hat{\theta}) := E[(\hat{\theta} - \theta)^2] = \text{Var}(\hat{\theta}) + [\text{Bias}(\hat{\theta})]^2$$

#### 推導：MSE = 變異數 + 偏差²

$$E[(\hat{\theta} - \theta)^2] = E[(\hat{\theta} - E[\hat{\theta}] + E[\hat{\theta}] - \theta)^2]$$

令 $a = \hat{\theta} - E[\hat{\theta}]$（偏差於其期望）、$b = E[\hat{\theta}] - \theta$（偏差）：

$$E[(a + b)^2] = E[a^2] + 2b \cdot E[a] + b^2$$

因為 $E[a] = E[\hat{\theta} - E[\hat{\theta}}] = 0$：

$$= E[(\hat{\theta} - E[\hat{\theta}])^2] + (E[\hat{\theta}] - \theta)^2 = \text{Var}(\hat{\theta}) + [\text{Bias}(\hat{\theta})]^2$$

### 偏差—變異數權衡（Bias-Variance Trade-off）

```
MSE = Bias² + Variance

高偏差低變異數  ←→  低偏差高變異數
（系統性偏移）      （散布範圍大）
```

**直觀**：射箭比喻
- **低偏差、低變異數**：箭都集中在靶心（最理想）
- **低偏差、高變異數**：箭平均在靶心，但散布到處都是
- **高偏差、低變異數**：箭集中但偏離靶心
- **高偏差、高變異數**：箭既偏離又散亂（最差）

> 在某些情況下，接受少許偏差（讓 $\text{Bias}^2$ 稍微 > 0），但大幅降低變異數，反而讓 MSE 更小。

---

## 5. 估計量的漸近性質：一致性與 LLN

### 一致性（Consistency）

$$\hat{\theta}_n \text{ 是一致估計量} \iff \forall \varepsilon > 0, \quad P(|\hat{\theta}_n - \theta| > \varepsilon) \to 0 \text{ as } n \to \infty$$

符號：$\text{plim}(\hat{\theta}_n) = \theta$，或 $\hat{\theta}_n \xrightarrow{p} \theta$。

**直觀**：樣本越大，估計量越緊緊圍繞在真實參數 $\theta$ 附近。當 $n \to \infty$ 時，$\hat{\theta}_n$ 會「收斂到」$\theta$。

---

### 大數法則（Law of Large Numbers, LLN）

$$Y_1, Y_2, \ldots, Y_n \overset{i.i.d.}{\sim} f, \quad E[Y_i] = \mu \implies \text{plim}(\bar{Y}_n) = \mu$$

**直觀**：擲硬幣擲夠多次，正面出現的比例會越來越接近 0.5。這就是「大數法則」在生活中的體現。

**重要推論**：plim 可以穿過連續函數

$$\text{plim}(\hat{\theta}) = \theta \implies \text{plim}(g(\hat{\theta})) = g(\theta) \quad \text{（若 }g\text{ 連續）}$$

**例子**：

$$S_n^2 \xrightarrow{p} \sigma^2 \implies S_n = \sqrt{S_n^2} \xrightarrow{p} \sqrt{\sigma^2} = \sigma$$

> ⚠️ **注意**：plim 可以穿過連續函數，但**期望值不行**（Jensen 不等式）：$E[\sqrt{S_n^2}] \ne \sqrt{E[S_n^2]} = \sigma$。

---

## 6. 漸近常態性與 CLT

### 中央極限定理（Central Limit Theorem, CLT）

$$Y_1, \ldots, Y_n \overset{i.i.d.}{\sim} f, \quad E[Y_i] = \mu, \quad \text{Var}(Y_i) = \sigma^2 \implies$$

$$\frac{\bar{Y}_n - \mu}{\sigma/\sqrt{n}} \xrightarrow{d} N(0, 1) \quad \text{as } n \to \infty$$

等價寫法：$\sqrt{n}(\bar{Y}_n - \mu) \xrightarrow{d} N(0, \sigma^2)$

**近似使用**：當 $n$ 夠大時：

$$\bar{Y}_n \overset{a}{\sim} N\!\left(\mu, \frac{\sigma^2}{n}\right)$$

**直觀**：無論母體分配長什麼樣子（Bernoulli、Uniform、Exponential……），只要是 i.i.d. 且有有限變異數，樣本平均 $\bar{Y}$ 的分配都會**隨 $n$ 增大而趨近常態分配**。

> **為什麼乘以 $\sqrt{n}$？**  
> 因為 $\bar{Y}$ 的變異數是 $\sigma^2/n$，當 $n \to \infty$ 時趨近於 0（集中在 $\mu$ 點上）。乘以 $\sqrt{n}$ 讓變異數保持在 $\sigma^2$，確保極限分配不退化。

---

## 7. 無偏性 vs. 一致性的差異

> 這兩個概念在有限樣本（$n$ 固定）vs. 漸近（$n \to \infty$）的角度下描述估計量的品質，**彼此獨立**。

### 對比表

| | **無偏性（Unbiasedness）** | **一致性（Consistency）** |
|--|---|---|
| **關注樣本大小** | 任意固定的 $n$ | $n \to \infty$ |
| **條件** | $E[\hat{\theta}] = \theta$ | $\hat{\theta}_n \xrightarrow{p} \theta$ |
| **含義** | 平均而言估得準 | 樣本夠大時估得準 |
| **關係** | 無偏 $\not\Rightarrow$ 一致 | 一致 $\not\Rightarrow$ 無偏 |

### 反例

**無偏但不一致**：令 $W_n = Y_1$（只用第一個觀測值）
- $E[W_n] = \mu$（無偏 ✓）
- $\text{Var}(W_n) = \sigma^2$ 不隨 $n$ 縮小，所以不一致 ✗

**一致但有偏**：令 $W_n = \left(1 + \frac{1}{n}\right)\bar{Y}$
- $E[W_n] = \left(1 + \frac{1}{n}\right)\mu \ne \mu$（有偏 ✗）
- $\text{plim}(W_n) = \mu$（一致 ✓，因為 $\frac{1}{n} \to 0$）

### 充分條件

若 $W_n$ 無偏且 $\text{Var}(W_n) \to 0$ as $n \to \infty$，則 $W_n$ 一致。

（例如：$\bar{Y}$ 無偏，且 $\text{Var}(\bar{Y}) = \sigma^2/n \to 0$，故一致。）

---

## 8. 統計推論的基本概念

### 名詞釐清

| 術語 | 符號 | 說明 |
|------|------|------|
| 母體標準差 | $\sigma$ | 母體的真實分散程度，未知 |
| 樣本標準差 | $S$ 或 $s$ | 用樣本估計的標準差 |
| **抽樣標準差**（理論） | $\sigma/\sqrt{n}$ | $\bar{Y}$ 的真實標準差 |
| **標準誤（Standard Error）** | $\text{se}(\bar{Y}) = S/\sqrt{n}$ | $\sigma/\sqrt{n}$ 的估計值 |

> **標準誤**衡量估計量的**不確定性**（Uncertainty）——樣本越大，標準誤越小，估計越精確。

### 抽樣分配（Sampling Distribution）

抽樣分配是估計量 $\hat{\theta}$ 在無數次重複抽樣下形成的分配。

> 我們實際上只有**一個**樣本，無法直接觀測抽樣分配，但可以透過：
> 1. **精確方法**：數學推導（如 $\bar{Y} \sim N(\mu, \sigma^2/n)$ 在常態母體下）
> 2. **漸近方法**：CLT 等漸近理論
> 3. **Bootstrap**：電腦模擬

---

## 9. 信賴區間

### 已知 $\sigma$ 的情況（常態母體）

**推導過程**：

已知 $\bar{Y} \sim N(\mu, \sigma^2/n)$，標準化得：

$$P\!\left(q(\alpha/2) < \frac{\bar{Y} - \mu}{\sigma/\sqrt{n}} < q(1 - \alpha/2)\right) = 1 - \alpha$$

整理不等式（以 $\mu$ 為中心）：

$$P\!\left(\bar{Y} - q(1-\alpha/2)\frac{\sigma}{\sqrt{n}} < \mu < \bar{Y} - q(\alpha/2)\frac{\sigma}{\sqrt{n}}\right) = 1 - \alpha$$

因為對稱分配，$q(\alpha/2) = -q(1-\alpha/2)$，所以 95% CI（$\alpha = 0.05$）為：

$$\left[\bar{y} \pm 1.96 \cdot \frac{\sigma}{\sqrt{n}}\right]$$

**直觀**：以樣本平均 $\bar{y}$ 為中心，往左右各延伸 $1.96$ 個標準誤所形成的區間。

---

### 未知 $\sigma$ 的情況（用樣本 $S$ 估計）

由於需要用 $S$ 替代未知的 $\sigma$，多了額外的不確定性：

$$\frac{\bar{Y} - \mu}{S/\sqrt{n}} \sim t_{n-1} \quad \text{（在常態母體下）}$$

95% CI：

$$\left[\bar{y} \pm c_{0.975} \cdot \text{se}(\bar{y})\right], \quad c_{0.975} = t_{n-1} \text{ 分配的 0.975 分位數}$$

> **為什麼用 $t$ 分配而非常態分配？**  
> 因為 $S$ 本身也是隨機的，其額外的不確定性使分配的尾部比標準常態**更厚**。$t$ 分配正好捕捉了這個額外的不確定性。

---

### 非常態母體的漸近 CI

當母體明顯非常態時，由 CLT 可知：

$$\frac{\bar{Y} - \mu}{S/\sqrt{n}} \overset{a}{\sim} N(0, 1)$$

因此漸近 95% CI 為：

$$\left[\bar{y} \pm 1.96 \cdot \text{se}(\bar{y})\right] \quad \text{（適用於大樣本）}$$

### 三種信賴區間對比

| 情境 | CI | 條件 |
|------|----|----|
| 已知 $\sigma$，常態母體 | $\bar{y} \pm 1.96 \cdot (\sigma/\sqrt{n})$ | 精確 CI |
| 未知 $\sigma$，常態母體 | $\bar{y} \pm c_{1-\alpha/2}^{t_{n-1}} \cdot (s/\sqrt{n})$ | 精確 CI |
| 任意母體 | $\bar{y} \pm 1.96 \cdot (s/\sqrt{n})$ | 漸近 CI（$n$ 夠大） |

---

### 信賴區間的機率解釋

> **正確解讀**：「95% CI 的意思是，若重複此抽樣過程無限多次，95% 的時候所構造的區間會包含真實參數 $\mu$。」
>
> **錯誤解讀**：「真實 $\mu$ 有 95% 的機率落在 $[L, U]$ 內。」（$\mu$ 是固定常數，不是隨機的！）

---

## 10. 假設檢定

### 基本框架

| 術語 | 說明 |
|------|------|
| **虛無假說 $H_0$** | 我們「預設正確」要試圖推翻的假說 |
| **對立假說 $H_1$** | 若 $H_0$ 被推翻，我們傾向接受的假說 |
| **顯著水準 $\alpha$** | 容許的第一型錯誤機率（常用 5% 或 1%） |
| **檢定統計量** | 根據數據計算的統計量，用來判斷是否拒絕 $H_0$ |

### 兩類型錯誤

| | $H_0$ 為真 | $H_1$ 為真 |
|--|--|--|
| **拒絕 $H_0$** | **第一型錯誤（False Positive）**，機率 = $\alpha$ | 正確（Power = $1 - \beta$） |
| **不拒絕 $H_0$** | 正確，機率 = $1 - \alpha$ | **第二型錯誤（False Negative）**，機率 = $\beta$ |

**直觀**：
- **第一型錯誤**：「冤枉好人」——$H_0$ 實際是真的，但我們卻拒絕了它。
- **第二型錯誤**：「放走壞人」——$H_0$ 實際是假的，但我們沒有足夠證據拒絕它。

---

### t 檢定（t-test）

設 $Y \sim N(\mu, \sigma^2)$，$\mu, \sigma^2$ 均未知。

**檢定 $H_0: \mu = \mu_0$ vs. $H_1: \mu \ne \mu_0$（雙尾）**

**檢定統計量**：

$$T = \frac{\bar{Y} - \mu_0}{S/\sqrt{n}} \sim t_{n-1} \quad \text{under } H_0$$

**觀測值**：

$$t = \frac{\bar{y} - \mu_0}{s/\sqrt{n}} = \frac{\bar{y} - \mu_0}{\text{se}(\bar{y})}$$

**決策規則**：

$$\text{拒絕 } H_0 \iff |t| > c_{\alpha/2} \quad (c_{\alpha/2} \text{ 為 } t_{n-1} \text{ 的 } (1-\alpha/2) \text{ 分位數})$$

**直觀**：$t$ 統計量衡量「樣本均值距離虛無假說值 $\mu_0$ 有幾個標準誤」。$|t|$ 越大，說明數據越難以在 $H_0$ 下出現，拒絕的理由越充分。

---

### 拒絕 vs. 不拒絕 $H_0$ 的含義

> ⚠️ **重要觀念**：
> - 「拒絕 $H_0$」= **強烈反對** $H_0$ 的證據
> - 「不拒絕 $H_0$」≠ 支持 $H_0$，只是「**證據不足以推翻**」
> - 不拒絕 $H_0$ 並不代表 $H_0$ 一定正確！

---

## 11. p 值

### 定義

$$p\text{-value} = P(\text{觀測到至少像現有數據這麼極端的結果} \mid H_0 \text{ 為真})$$

| 檢定類型 | $H_0$ | $H_1$ | p 值公式 |
|---------|-------|-------|---------|
| 右尾檢定 | $\mu \le \mu_0$ | $\mu > \mu_0$ | $P(T \ge t \mid H_0)$ |
| 左尾檢定 | $\mu \ge \mu_0$ | $\mu < \mu_0$ | $P(T \le t \mid H_0)$ |
| 雙尾檢定 | $\mu = \mu_0$ | $\mu \ne \mu_0$ | $P(\|T\| \ge \|t\| \mid H_0)$ |

### p 值的決策規則

$$\text{拒絕 } H_0 \iff p\text{-value} < \alpha$$

### p 值的直觀解釋

> p 值是「邊際顯著水準」——它告訴你：若要拒絕 $H_0$，你的顯著水準 $\alpha$ **最小需要多大**？
>
> 例如 p-value = 0.03：
> - 在 $\alpha = 0.05$ 下：拒絕 $H_0$（$0.03 < 0.05$）
> - 在 $\alpha = 0.01$ 下：不拒絕 $H_0$（$0.03 > 0.01$）

> ⚠️ **常見誤解**：「p = 0.03 代表 $H_0$ 有 3% 機率是真的。」❌  
> **正確解讀**：「假設 $H_0$ 為真，觀測到這樣的數據或更極端的數據的機率是 3%。」

---

### 用信賴區間做假設檢定

若已構造 $(1-\alpha)$ 信賴區間 $[L, U]$：

$$\text{拒絕 } H_0: \mu = \mu_0 \iff \mu_0 \notin [L, U]$$

> **直觀**：信賴區間內的所有 $\mu_0$ 都是「在顯著水準 $\alpha$ 下不被數據拒絕的假說」。

---

## 12. 統計顯著性 vs. 實質顯著性

### 兩者差異

| | **統計顯著性** | **實質（經濟）顯著性** |
|--|---|---|
| **問的問題** | 效果顯著**不為零**嗎？ | 效果的**大小**有實際意義嗎？ |
| **取決於** | 樣本大小 $n$ | 估計量的符號與量級 |
| **工具** | $t$ 統計量、p 值 | 點估計值 $\hat{\theta}$、信賴區間 |

### 實例：高速公路拓寬效果

- $Y \sim N(\mu, \sigma^2)$：通勤時間變化（分鐘）
- $H_0: \mu = 0$（無效果）vs. $H_1: \mu < 0$（減少通勤時間）
- $n = 900$，$\bar{y} = -3.6$，$s = 32.7$

$$t = \frac{-3.6}{32.7/\sqrt{900}} \approx -3.30, \quad p\text{-value} \approx 0.0005$$

**結論**：
- **統計上**：高度顯著（p < 0.001），強烈拒絕 $H_0$
- **實質上**：平均縮短 3.6 分鐘通勤時間，對每日通勤者是否有意義，需判斷

> **教訓**：大樣本容易讓微小效果達到統計顯著；實際應用中**永遠要同時報告點估計值和信賴區間**，不能只看 p 值。

---

## 13. 整體流程串接

```
母體 f(y; θ)
│
├── 隨機抽樣 Y₁, ..., Yₙ ~ f（i.i.d.）
│
├── 計算統計量（如 Ȳ, S²）
│    │
│    ├── 點估計：ȳ 是 μ 的最佳猜測
│    │
│    ├── 抽樣分配（Sampling Distribution of Ȳ）
│    │    ├── 精確：常態母體 → Ȳ ~ N(μ, σ²/n)
│    │    └── 漸近：CLT → Ȳ ≈ N(μ, σ²/n) 大樣本
│    │
│    ├── 信賴區間（CI）→ 參數的合理範圍
│    │    └── 95% CI: [ȳ ± 1.96 · se(ȳ)]
│    │
│    └── 假設檢定（Hypothesis Testing）
│         ├── 設定 H₀ 和 H₁
│         ├── 計算 t 統計量
│         ├── 比較 |t| 與臨界值，或計算 p 值
│         └── 結論：拒絕或不拒絕 H₀
│
└── 解讀：統計顯著性 + 實質顯著性
```

---

## 快速比較：有限樣本 vs. 漸近性質

| 性質 | 類別 | 何時適用 | 主要工具 |
|------|------|---------|---------|
| 無偏性 | 有限樣本 | 任意 $n$ | $E[\hat{\theta}] = \theta$ |
| 效率性 | 有限樣本 | 任意 $n$（比較無偏估計量） | $\text{Var}(\hat{\theta})$ |
| MSE | 有限樣本 | 任意 $n$（可比較有偏估計量） | Bias² + Var |
| 一致性 | 漸近 | $n \to \infty$ | LLN，plim |
| 漸近常態性 | 漸近 | $n \to \infty$ | CLT |
