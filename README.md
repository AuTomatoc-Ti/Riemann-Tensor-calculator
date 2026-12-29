# Riemann tensor calculator

這個專案用 SymPy 在座標基底中由度量計算 Christoffel 符號、Riemann 張量、Ricci 張量、純量曲率與 Einstein 張量。核心 API 是：

```python
from riemann_tensor import compute_curvature, lower_riemann
result = compute_curvature(g, coords)
```

`g` 是由 SymPy 表達式組成的 `n × n` 度量矩陣，`coords` 是固定順序的座標 tuple。`compute_curvature` 回傳 `coords`、`metric`、`inverse_metric`、`christoffel`、`riemann`、`ricci`、`scalar`、`einstein`。索引從 0 開始；`christoffel[a,b,c]` 表示 \(\Gamma^a{}_{bc}\)，`riemann[a,b,c,d]` 表示 \(R^a{}_{bcd}\)。舊 notebook 的 `gamma[k][i,j]` 與新表示法 `gamma[k,i,j]` 相同。

採用的定義是

\[
\Gamma^a{}_{bc}=\frac12g^{ae}(\partial_b g_{ce}+\partial_c g_{be}-\partial_e g_{bc}),
\]
\[
R^a{}_{bcd}=\partial_c\Gamma^a{}_{bd}-\partial_d\Gamma^a{}_{bc}
+\Gamma^a{}_{ce}\Gamma^e{}_{bd}-\Gamma^a{}_{de}\Gamma^e{}_{bc},
\]
\[
R_{bd}=R^a{}_{bad},\qquad R=g^{bd}R_{bd},\qquad G_{bd}=R_{bd}-\frac12Rg_{bd}.
\]

正半徑為 \(A\) 的二維球面度量 \(A^2(d\theta^2+\sin^2\theta\,d\phi^2)\) 應得到純量曲率 \(2/A^2\)。座標域應明確寫成 \(A>0\)、\(r>0\)、以及球面座標的 \(0<\theta<\pi\)。尺度 \(A\) 是常數符號，不是座標。座標表示的行列式仍可能在被排除的座標點為零。

## 安裝與使用

需要 Python 3.10 以上。開發環境使用：

```bash
pip install -e ".[dev]"
python -m pytest -q tests/unit
python -m pytest -q tests/regression
python -m pytest -q tests/integration
```

命令列範例：

```bash
python -m riemann_tensor --example sphere --radius 2 --format json
python -m riemann_tensor --example sphere --radius 2 --format latex
python -m riemann_tensor --example cartesian --format json
python -m riemann_tensor --example polar --format json
python -m riemann_tensor --example minkowski --format json
```

JSON 與 LaTeX 輸出的稀疏張量都以含索引的 record 陣列表示，零項不必逐項列出。模組分工為 `src/riemann_tensor/core.py`、`src/riemann_tensor/__init__.py` 與 `src/riemann_tensor/__main__.py`。測試分為 `tests/unit`、`tests/regression` 與 `tests/integration`。

## 範圍與安全邊界

核心假設是平滑且非退化的座標基底度量。它不是一般 frame 計算器，也不處理 torsion。輸入應直接建立為 SymPy `Symbol` 與表達式；不要對不受信任的遠端文字呼叫 `sympify`。舊版內容只有二維 demo，且把輸入、列印與數學計算混在一起，未提供完整曲率鏈。本版把數學計算放入可匯入 API，CLI 與 notebook 只負責示範與呈現。

實作應維持 source commit `9c883d2e0c30daaf4a3d2275053070d51acacc1c` 所定義的索引慣例，並參考 [SymPy diffgeom 官方文件](https://docs.sympy.org/latest/modules/diffgeom.html)。目前沒有 Weyl 或 Kretschmann API。未來可另行規劃：四維以上 Weyl 張量、三維 Weyl 為零、二維 Weyl 的明確約定、完整度量縮併的 Kretschmann 純量，以及 Schwarzschild 的 Ricci 為零但 Riemann 不為零案例。這些都不是目前版本的功能。

歷史檔名 `chirstoffel-symbols-nxn.ipynb` 的拼字刻意保留，既有連結請繼續使用。
