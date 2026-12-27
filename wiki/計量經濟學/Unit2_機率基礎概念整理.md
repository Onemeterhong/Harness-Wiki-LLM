---
tags:
  - 計量經濟學
  - 機率論
  - Unit2
aliases:
  - 機率基礎
  - 隨機變數
up: "[[計量經濟學索引]]"
related: "[[Unit3_數理統計基礎概念整理]]"
---

# Unit 2：機率基礎概念整理

> **來源**：Introductory Econometrics I — Unit 2: Review of Fundamentals of Probability  
> Instructor: Jen-Che Liao｜National Chengchi University｜Sep 17, 2026  
> 參考教材：Wooldridge Math Refresher B

---

## 目錄

1. [隨機變數與分配](#1-隨機變數與分配)
2. [pmf、pdf 與 cdf](#2-pmfpdf-與-cdf)
3. [分位數（Quantiles）](#3-分位數quantiles)
4. [聯合、邊際與條件分配](#4-聯合邊際與條件分配)
5. [獨立性、均值獨立與零相關的差異](#5-獨立性均值獨立與零相關的差異)
6. [期望值與變異數](#6-期望值與變異數)
7. [共變數與相關係數](#7-共變數與相關係數)
8. [偏態與峰態](#8-偏態與峰態)
9. [條件期望值（CEF）](#9-條件期望值cef)
10. [常態分配及相關分配](#10-常態分配及相關分配)
11. [四大分配關係總整理](#11-四大分配關係總整理)

---

## 1. 隨機變數與分配

### 核心概念

| 術語 | 定義 |
|------|------|
| **隨機實驗** | 可重複進行、結果無法事先確定的程序 |
| **樣本空間 Ω** | 所有可能結果的集合 |
| **隨機變數 X** | 將 Ω 中每個結果 ω 對應到一個實數的函數：$X: \Omega \to \mathbb{R}$ |
| **離散型 rv** | 值域 D 為可數集合，例如 $\{0, 1, 2\}$ |
| **連續型 rv** | 值域 D 為一個區間，例如 $\mathbb{R}$ 或 $[0, \infty)$ |

### 直觀說明

> 把「隨機變數」想成一個**翻譯機**：隨機實驗的結果（例如擲骰子出現「3 點」）本身只是文字，而隨機變數把它翻譯成一個**數字**，讓我們可以做數學運算。

---

## 2. pmf、pdf 與 cdf

### 三者定義對比

| | **pmf** | **pdf** | **cdf** |
|--|---------|---------|---------|
| 適用 | 離散型 rv | 連續型 rv | 兩者均適用 |
| 符號 | $P(X = x_j) = p_j$ | $f_X(x)$ | $F(x) = P(X \le x)$ |
| 條件 | $0 < p_j < 1$，$\sum_j p_j = 1$ | $f_X(x) \ge 0$，$\int_{-\infty}^{\infty} f_X(x)\,dx = 1$ | 單調遞增，右連續 |
| 意義 | X 取某值的**確切機率** | 機率**密度**（不是機率本身） | X 落在 $(-\infty, x]$ 的機率 |

### 直觀說明

- **pmf**：像一個**條形圖**，每根柱子高度等於那個點的機率。
- **pdf**：像一條**曲線**，曲線下方的**面積**才是機率。單一點的機率為 0。
- **cdf**：像一個**累積計分板**，$F(x)$ 告訴你「到 $x$ 為止，已經累積了多少機率」。

### cdf 重要性質

$$F(x) \text{ 單調遞增，} \quad \lim_{x \to -\infty} F(x) = 0, \quad \lim_{x \to \infty} F(x) = 1$$

$$P(a < X \le b) = F(b) - F(a)$$

$$P(X > c) = 1 - F(c)$$

> **記憶訣竅**：cdf 就是「累積到 $x$ 的機率」，$F(b) - F(a)$ 就是「從 $a$ 到 $b$ 這段區間的機率」。

---

## 3. 分位數（Quantiles）

### 定義

$$q(\tau) := \inf\{x \in \mathbb{R} : F(x) \ge \tau\}, \quad 0 < \tau < 1$$

若 $F$ 嚴格遞增，則 $q(\tau) = F^{-1}(\tau)$，即 $F(q(\tau)) = \tau$。

### 常見特殊分位數

| 分位數 | τ 值 | 別名 |
|--------|------|------|
| 中位數 | 0.5 | 第 50 百分位 |
| 四分位數 | 0.25, 0.5, 0.75 | 第 25、50、75 百分位 |
| 十分位數 | 0.1, 0.2, ..., 0.9 | — |

### 直觀說明

> $q(\tau)$ 就是一個**門檻值**：有比例 $\tau$ 的數據落在這個門檻以下。  
> 例如 $q(0.95) = 1.645$（標準常態）表示有 95% 的機率落在 1.645 以下。

### 應用：尋找臨界值

若 $X \sim F$（對稱且嚴格遞增），要找 $c > 0$ 使得 $P(-c \le X \le c) = 1 - \alpha$：

$$P(-c \le X \le c) = 1 - \alpha \implies c = q(1 - \alpha/2) = F^{-1}(1 - \alpha/2)$$

當 $F = \Phi$（標準常態），$z_{\alpha/2} := \Phi^{-1}(1 - \alpha/2)$。

---

## 4. 聯合、邊際與條件分配

### 三者關係

$$\underbrace{f_{XY}(x, y)}_{\text{聯合分配}} \xrightarrow{\text{積分/加總}} \underbrace{f_X(x), f_Y(y)}_{\text{邊際分配}}$$

$$\underbrace{f_{Y|X}(y|x)}_{\text{條件分配}} = \frac{f_{XY}(x, y)}{f_X(x)}$$

### 邊際分配（Marginal Distribution）

$$f_X(x) = \begin{cases} \displaystyle\sum_y P(X=x, Y=y) & \text{（離散）} \\[6pt] \displaystyle\int_{-\infty}^{\infty} f_{XY}(x, y)\,dy & \text{（連續）} \end{cases}$$

> ⚠️ **重要**：知道兩個邊際分配 $f_X$ 和 $f_Y$，**不足以**還原聯合分配 $f_{XY}$！相同邊際分配可以對應完全不同的聯合分配（即不同的相關結構）。

### 直觀說明

- **聯合分配**：描述 X 和 Y 同時發生的完整機率圖。
- **邊際分配**：把另一個變數「加總消掉」後，只看某一個變數的分配。就像只看表格的某一行或列的總和。
- **條件分配**：在已知 X = x 的情況下，Y 的分配。就像「在已知收入的情況下，儲蓄的分配」。

---

## 5. 獨立性、均值獨立與零相關的差異

> 這是計量經濟學中最容易搞混的三個概念，**強度由強到弱**：
> $$\text{完全獨立} \implies \text{均值獨立} \implies \text{零相關（Uncorrelated）}$$

### 完全獨立（Full Independence）

$$X \perp\!\!\!\perp Y \iff f_{XY}(x, y) = f_X(x) \cdot f_Y(y) \quad \forall x, y$$

**直觀**：知道 X 的值，對 Y 的整個**分配**完全沒有任何資訊。

**推論**：
- $E[XY] = E[X] \cdot E[Y]$
- $\text{Cov}(X, Y) = 0$
- $\text{Var}(X \pm Y) = \text{Var}(X) + \text{Var}(Y)$

### 均值獨立（Mean Independence）

$$E[Y | X] = E[Y]$$

**直觀**：知道 X 的值，對 Y 的**平均值**沒有幫助，但可能影響其他特徵（如變異數）。

### 零相關（Uncorrelated）

$$\text{Cov}(X, Y) = 0 \iff E[XY] = E[X] \cdot E[Y]$$

**直觀**：X 和 Y 之間**沒有線性關係**，但可能存在非線性關係！

### 反向不成立的例子

- **零相關 $\not\Rightarrow$ 獨立**：令 $X \sim U(-1, 1)$，$Y = X^2$。則 $\text{Cov}(X, Y) = 0$，但 $Y$ 完全由 $X$ 決定（非線性相依）。
- **均值獨立 $\not\Rightarrow$ 獨立**：$E[Y|X] = E[Y]$ 但 $\text{Var}(Y|X)$ 可能依然依賴 X。

---

## 6. 期望值與變異數

### 期望值（Expectation）

$$E[X] = \begin{cases} \displaystyle\sum_x x \cdot f_X(x) & \text{（離散）} \\[6pt] \displaystyle\int_{-\infty}^{\infty} x \cdot f_X(x)\,dx & \text{（連續）} \end{cases}$$

**直觀**：期望值是分配的「重心」，即長期平均值。

#### 期望值重要性質

| 性質 | 公式 |
|------|------|
| 線性 | $E[aX + b] = aE[X] + b$ |
| 多變數線性 | $E[aX + bY + c] = aE[X] + bE[Y] + c$ |
| 獨立乘積 | $X \perp\!\!\!\perp Y \implies E[XY] = E[X]E[Y]$ |

#### Jensen 不等式

若 $g$ 為**凸函數**（如 $e^x$、$x^2$）：
$$g(E[X]) \le E[g(X)]$$

若 $g$ 為**凹函數**（如 $\log x$、$\sqrt{x}$）：
$$E[g(X)] \le g(E[X])$$

**具體例子**：
- $e^{E[X]} \le E[e^X]$（常用於對數常態分析）
- $E[\log X] \le \log(E[X])$
- $E[X^{1/2}] \le (E[X])^{1/2}$

> **直觀**：凸函數向上彎，所以其期望值比直接對期望值取函數來得**大**；凹函數向下彎，反之。

---

### 變異數（Variance）

$$\text{Var}(X) := E[(X - \mu_X)^2], \quad \mu_X \equiv E[X]$$

**直觀**：衡量數據與其平均值之間的**平均平方距離**，即分配的「分散程度」。

#### 計算公式（常用推導）

$$\text{Var}(X) = E[X^2] - (E[X])^2$$

**推導**：

$$\text{Var}(X) = E[(X - \mu)^2] = E[X^2 - 2\mu X + \mu^2]$$
$$= E[X^2] - 2\mu \cdot E[X] + \mu^2 = E[X^2] - 2\mu^2 + \mu^2 = E[X^2] - \mu^2$$

#### 變異數重要性質

| 性質 | 公式 |
|------|------|
| 線性縮放 | $\text{Var}(aX + b) = a^2 \text{Var}(X)$（平移不影響） |
| 加法（含共變數） | $\text{Var}(aX + bY) = a^2\text{Var}(X) + b^2\text{Var}(Y) + 2ab\text{Cov}(X,Y)$ |
| 獨立加法 | $X \perp\!\!\!\perp Y \implies \text{Var}(X \pm Y) = \text{Var}(X) + \text{Var}(Y)$ |
| 退化分配 | $\text{Var}(X) = 0 \iff P(X = c) = 1$ |

### 標準化（Standardization）

$$Z \equiv \frac{X - \mu}{\sigma} \implies E[Z] = 0, \quad \text{Var}(Z) = 1$$

**直觀**：把任意分配「移中心到 0，縮放到標準差為 1」，方便比較不同尺度的變數。

---

### 動差（Moments）

| | 定義 |
|--|------|
| **第 m 階動差** | $\mu'_m := E[X^m]$ |
| **第 m 階中央動差** | $\mu_m := E[(X - \mu)^m]$ |
| **一階動差** | $\mu'_1 = E[X] = \mu$（平均） |
| **二階中央動差** | $\mu_2 = \text{Var}(X)$（變異數） |
| **三階中央動差** | $\mu_3$（偏態相關） |
| **四階中央動差** | $\mu_4$（峰態相關） |

> **注意**：Cauchy 分配的期望值不存在（$E|X| = \infty$），說明並非所有分配都有有限動差。

---

## 7. 共變數與相關係數

### 三種線性相依的衡量方式

#### 1. 共變數（Covariance）

$$\text{Cov}(X, Y) := E[(X - \mu_X)(Y - \mu_Y)]$$

**計算簡便公式**：

$$\text{Cov}(X, Y) = E[XY] - E[X] \cdot E[Y]$$

**推導**：

$$\text{Cov}(X,Y) = E[(X-\mu_X)(Y-\mu_Y)] = E[XY - \mu_X Y - \mu_Y X + \mu_X\mu_Y]$$
$$= E[XY] - \mu_X E[Y] - \mu_Y E[X] + \mu_X\mu_Y = E[XY] - \mu_X\mu_Y$$

**缺點**：受尺度影響，不易比較不同量綱的變數。

#### 2. 相關係數（Correlation）

$$\rho_{XY} := \text{Corr}(X, Y) = \frac{\text{Cov}(X, Y)}{\text{sd}(X) \cdot \text{sd}(Y)} = \frac{\sigma_{XY}}{\sigma_X \sigma_Y}$$

**性質**：

$$-1 \le \rho_{XY} \le 1$$

| 值 | 意義 |
|----|------|
| $\rho = 1$ | 完全正線性相關 |
| $\rho > 0$ | 正相關 |
| $\rho = 0$ | 無線性相關 |
| $\rho < 0$ | 負相關 |
| $\rho = -1$ | 完全負線性相關 |

**縮放不變性**：對 $\text{Corr}(aX+b, cY+d)$：
- 若 $ac > 0$：結果不變
- 若 $ac < 0$：結果取負號

> ⚠️ **重要提醒**：$\text{Cov}(X,Y) = 0 \not\Rightarrow X \perp\!\!\!\perp Y$！零相關只代表**沒有線性關係**，非線性關係仍可存在。

---

## 8. 偏態與峰態

### 偏態（Skewness）

$$\text{Skewness} = E\left[\left(\frac{X - \mu_X}{\sigma_X}\right)^3\right]$$

| 值 | 意義 |
|----|------|
| $> 0$ | 右偏（右尾較長） |
| $= 0$ | 對稱 |
| $< 0$ | 左偏（左尾較長） |

**直觀**：偏態 > 0 表示資料的「尾巴向右延伸」，大多數值集中在左側，平均值被右側極端值拉高。

### 峰態（Kurtosis）

$$\text{Kurtosis} = E\left[\left(\frac{X - \mu_X}{\sigma_X}\right)^4\right]$$

| 值 | 類型 | 意義 |
|----|------|------|
| $> 3$ | Leptokurtic（尖峰） | 厚尾，比常態有更多極端值 |
| $= 3$ | Mesokurtic | 同常態分配 |
| $< 3$ | Platykurtic（低峰） | 薄尾，極端值較少 |

**直觀**：峰態描述分配「尾部有多厚」。金融資產回報通常有厚尾（峰態 > 3），代表極端事件比常態假設更常發生。

---

## 9. 條件期望值（CEF）

### 定義

$$E[Y|X=x] = \begin{cases} \displaystyle\sum_y y \cdot f_{Y|X}(y|x) & \text{（離散 Y）} \\[6pt] \displaystyle\int y \cdot f_{Y|X}(y|x)\,dy & \text{（連續 Y）} \end{cases}$$

**直觀**：$E[Y|X=x]$ 是「在已知 X = x 的條件下，Y 的平均值」。

### CEF 重要性質

| 性質 | 公式 | 直觀說明 |
|------|------|---------|
| CE.1 | $E[c(X) \mid X] = c(X)$ | 已知 X，X 的函數就是確定值 |
| CE.2（線性） | $E[a(X)Y + b(X) \mid X] = a(X)E[Y\mid X] + b(X)$ | 已知 X 的函數可提出 |
| CE.3 | $X \perp\!\!\!\perp Y \Rightarrow E[Y\mid X] = E[Y]$ | 獨立時，X 對 Y 的均值無資訊 |
| CE.4（LIE） | $E[E[Y\mid X]] = E[Y]$ | 「對條件期望再取期望」等於無條件期望 |
| CE.5 | $E[Y\mid X] = E[Y] \Rightarrow \text{Cov}(a(X), Y) = 0$ | 均值獨立 $\Rightarrow$ X 的任意函數與 Y 都不相關 |

### 重複期望定律（LIE）的直觀

> 想像你要估計全台灣人的平均薪資。你可以先算每個縣市的平均薪資，再對各縣市的平均薪資取加權平均（以縣市人口比例加權）——結果與直接計算全台灣平均薪資相同。

$$E[E[Y|X]] = E[Y]$$

### 條件變異數

$$\text{Var}(Y|X=x) := E[(Y - E[Y|X=x])^2 \mid X=x] = E[Y^2|X=x] - (E[Y|X=x])^2$$

> **注意**：$E[\text{Var}(Y|X)] \ne \text{Var}(Y)$（條件變異數的期望值 $\ne$ 無條件變異數）

---

## 10. 常態分配及相關分配

### 常態分配 $X \sim N(\mu, \sigma^2)$

$$f(x) = \frac{1}{\sigma\sqrt{2\pi}} \exp\!\left(-\frac{(x-\mu)^2}{2\sigma^2}\right), \quad -\infty < x < \infty$$

#### 標準常態 $Z \sim N(0, 1)$

$$\phi(z) = \frac{1}{\sqrt{2\pi}} e^{-z^2/2}, \qquad \Phi(z) = P(Z \le z) = \int_{-\infty}^z \phi(z)\,dz$$

**重要計算公式**：

$$P(Z < -c) = P(Z > c) = 1 - \Phi(c)$$
$$P(a \le Z \le b) = \Phi(b) - \Phi(a)$$
$$P(|Z| > c) = 2[1 - \Phi(c)]$$

#### 常態分配重要性質

- $X \sim N(\mu, \sigma^2) \Rightarrow aX + b \sim N(a\mu + b, a^2\sigma^2)$
- 聯合常態時，$X \perp\!\!\!\perp Y \iff \text{Cov}(X, Y) = 0$（只有常態分配有此性質！）
- 獨立常態的線性組合仍為常態

---

### 對數常態分配 $X \sim \text{Lognormal}(\mu, \sigma^2)$

$$\log(X) = Y \sim N(\mu, \sigma^2) \implies X = e^Y \sim \text{Lognormal}(\mu, \sigma^2)$$

> **注意**：$\mu, \sigma^2$ 是 $\log(X)$ 的均值和變異數，**不是** $X$ 的均值和變異數。

**適用場合**：非負且右偏的變數，例如薪資、房價、資產價格。

---

### 卡方分配 $X \sim \chi^2_n$

**定義（從標準常態推導）**：

$$Z_1, Z_2, \ldots, Z_n \overset{i.i.d.}{\sim} N(0,1) \implies X := \sum_{i=1}^n Z_i^2 \sim \chi^2_n$$

**特性**：

| 性質 | 值 |
|------|---|
| $E[X]$ | $n$ |
| $\text{Var}(X)$ | $2n$ |
| 形狀 | 右偏、Leptokurtic |
| $n \to \infty$ 時 | 近似 $N(n, 2n)$ |

**直觀**：$\chi^2_n$ 就是把 $n$ 個標準常態平方後加總。自由度 $n$ 越大，分配越對稱、越接近常態。

---

### Student t 分配 $T \sim t_n$

**定義（從標準常態與卡方推導）**：

$$Z \sim N(0,1), \quad X \sim \chi^2_n, \quad Z \perp\!\!\!\perp X \implies T := \frac{Z}{\sqrt{X/n}} \sim t_n$$

**特性**：
- 對稱、鐘形，但比標準常態**尾部更厚**
- $n$ 越大，越接近 $N(0, 1)$
- 計量經濟學假設檢定的主力分配（t 檢定）

**直觀**：當樣本標準差未知、需用樣本估計時，用 $t$ 分配代替標準常態，因為不確定性使尾部更厚。

---

### F 分配 $F \sim F_{k_1, k_2}$

**定義（從兩個卡方推導）**：

$$X_1 \sim \chi^2_{k_1}, \quad X_2 \sim \chi^2_{k_2}, \quad X_1 \perp\!\!\!\perp X_2 \implies F := \frac{X_1/k_1}{X_2/k_2} \sim F_{k_1, k_2}$$

**特性**：非負、右偏。多元迴歸分析中聯合假設檢定的主要分配。

**直觀**：F 分配比較兩組卡方「每單位自由度的平均」，常用於 ANOVA 或多個係數同時顯著的聯合檢定。

---

## 11. 四大分配關係總整理

```
標準常態 N(0,1)
│
├── Z² ~ χ²(1)                    （一個標準常態的平方）
│
├── ΣZᵢ² ~ χ²(n)                  （n 個獨立標準常態的平方和）
│    │
│    └── χ²(k₁)/k₁ ÷ χ²(k₂)/k₂ ~ F(k₁, k₂)   （F 分配）
│         │
│         └── k₁F → χ²(k₁) 當 k₂ → ∞
│
└── Z / √(χ²(n)/n) ~ t(n)         （t 分配）
     │
     └── t(k₂)² = Z²/(χ²(k₂)/k₂) ~ F(1, k₂)
```

### 重要等量關係

$$Z \sim N(0,1) \implies Z^2 \sim \chi^2_1 = F_{1,\infty}$$

$$T \sim t_{k_2} \implies T^2 = \frac{Z^2}{X/k_2} \sim F_{1,k_2}$$

$$F \sim F_{k_1,k_2} \implies k_1 F \xrightarrow{k_2 \to \infty} \chi^2_{k_1}$$

### 正式定理（抽樣定理）

設 $X_1, \ldots, X_n \overset{i.i.d.}{\sim} N(\nu, \sigma^2)$，令 $\bar{X} = \frac{1}{n}\sum X_i$，$S^2 = \frac{1}{n-1}\sum(X_i - \bar{X})^2$，則：

1. $\bar{X} \sim N(\mu, \sigma^2/n)$
2. $\bar{X}$ 與 $S^2$ 相互獨立
3. $\dfrac{(n-1)S^2}{\sigma^2} \sim \chi^2_{n-1}$
4. $T = \dfrac{\bar{X} - \mu}{S/\sqrt{n}} \sim t_{n-1}$

---

## 快速比較表：四大分配

| | $N(\mu, \sigma^2)$ | $\chi^2_n$ | $t_n$ | $F_{k_1,k_2}$ |
|--|:--:|:--:|:--:|:--:|
| **對稱** | ✓ | ✗（右偏） | ✓ | ✗（右偏） |
| **可取負值** | ✓ | ✗ | ✓ | ✗ |
| **均值** | $\mu$ | $n$ | $0$（$n>1$） | $k_2/(k_2-2)$（$k_2>2$） |
| **主要用途** | 描述母體分配 | 變異數推論 | 均值假設檢定 | 聯合假設檢定 |
| **大樣本行為** | — | 趨近常態 | 趨近 $N(0,1)$ | — |
