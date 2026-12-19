# make.fun Minesweeper Logic Blitz

- **狀態**：作品製作中，未報名
- **比賽鏈接**：https://make.fun/bounty/u-bryanphan-minesweeper-logic-blitz-fastest-safe-cell-fd1e26af
- **截止時間**：2026-12-27 04:00 UTC（= 台北 12:00 UTC+8）
- **獎金 / 名額**：獎池現 $18.37 / 前 5 名（4.44 / 3.76 / 3.39×3）
- **參賽成本**：入場費 1.85 USDC / 賬號（可每天改進重交最多 5 次）

## 已核對規則（Muse 2026-12-19 17:16 UTC+8 核對）
- **入口與語言**：Python `main.py`。
- **題面要求**：讀取一批部分揭示的掃雷盤，對每盤輸出一行 `MINES SAFE`——在所有與已揭示數字一致、且總雷數恰為 `M` 的合法佈雷中，未知格 `'?'` 裡必為雷的數量與必安全的數量。
- **輸入規格**：第一行 `T`（`1..32`），每盤首行 `R C M`（`2 <= R, C <= 12`），接著 `R` 行每行 `C` 個字符（`'0'..'8'` 或 `'?'`）。
- **雙接口支持**：brief 同時提及 `/input/<id>.in` → `/output/<id>.out` 與 `stdin` 樣例；代碼同時支持兩種模式（`/input` 目錄存在且包含 `.in` 文件時讀寫文件，否則讀 `stdin` 寫 `stdout`）。
- **評分與排名**：全對者按總 CPU 時間最快者勝。
- **官方樣例**：輸入 `2 / 2 3 2 / 2?? / 2?2 / 2 3 1 / 1?1 / 111`，期望輸出 `2 1` 與 `1 0`。

## 本地文件說明
- [main.py](file:///C:/contest-hub/contests/makefun-minesweeper/main.py)：位掩碼約束傳播 + 連通分量分解 + Frontier DP + 全局總雷數雙向匯總求解器。
- [bench.py](file:///C:/contest-hub/contests/makefun-minesweeper/bench.py)：官方樣例、批量文件模式、邊界用例、1,000 題隨機暴力對拍與 `12x12` 壓力基準測試。

## 待核對事項
- 報名後複核 `/input` 文件命名是否固定為 `<id>.in`（以及有無空盤/異常格式邊界）。
- 核實平台 AI 輔助規定、入場費支付與領獎錢包流程（須由 Ace 最終確認）。
