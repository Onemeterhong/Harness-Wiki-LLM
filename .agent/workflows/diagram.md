---
description: 產生 production-quality SVG technical diagrams（包含架構圖、流程圖等）— 邏輯本體在 .claude/skills/diagram/SKILL.md
---

# /diagram — 產生系統架構與技術圖表

**邏輯本體住在** [`.claude/skills/diagram/SKILL.md`](../../.claude/skills/diagram/SKILL.md)。  
這份 workflow 是 Antigravity 用的入口薄殼；請打開上述本體，**遵循指引完成繪圖**。

## 使用方式

```
/diagram <描述你要畫的圖表與風格>
```

例如：
```
/diagram Draw a Mem0 memory architecture diagram in style 1 (Flat Icon)
```

## 你（agent）的動作

1. 讀 [`.claude/skills/diagram/SKILL.md`](../../.claude/skills/diagram/SKILL.md) 取得本次工作流的完整 SOP 與可用資源。
2. 完整執行該技能的需求，包含挑選樣式、產生 SVG、轉出 PNG 等。
3. 若使用者沒在 `/diagram` 後面附上描述，先問使用者「請描述你想畫什麼圖表？」再開工。

> 🔁 這份 workflow 是 Antigravity slash command 的薄殼。真正的邏輯在 `.claude/skills/diagram/SKILL.md`。
