# 實作方向

## 目標與固定慣例

本專案的第一個版本是互動式二維示範。它只計算 Christoffel 符號，並把輸入、列印和數學運算放在同一份 notebook。新版應先建立可測試的純 API，再由 CLI 與 notebook 呼叫它。核心只接受座標基底中的平滑、非退化度量。Python 版本為 3.10 以上，符號運算交給 SymPy。

令座標為 \(x^0,\ldots,x^{n-1}\)，度量為對稱矩陣 \(g_{ab}\)，逆矩陣為 \(g^{ab}\)。全專案固定採用零起始索引與下列慣例：

\[
\Gamma^a{}_{bc}=\frac12\sum_e g^{ae}
(\partial_b g_{ce}+\partial_c g_{be}-\partial_e g_{bc}).
\]

\[
R^a{}_{bcd}=\partial_c\Gamma^a{}_{bd}-\partial_d\Gamma^a{}_{bc}
+\sum_e(\Gamma^a{}_{ce}\Gamma^e{}_{bd}-\Gamma^a{}_{de}\Gamma^e{}_{bc}).
\]

\[
R_{bd}=\sum_aR^a{}_{bad},\qquad
R=\sum_{b,d}g^{bd}R_{bd},\qquad
G_{bd}=R_{bd}-\frac12R g_{bd}.
\]

因此 `gamma[a,b,c]` 是 \(\Gamma^a{}_{bc}\)，`riemann[a,b,c,d]` 是 \(R^a{}_{bcd}\)。舊程式的 `gamma[k][i,j]` 只是同一資料的巢狀表示。正半徑球面的驗證值是 \(R=2/A^2\)，且曲率符號必須與上式一致。

## 模組分工與 API

`src/riemann_tensor/core.py` 應放置矩陣檢查、逆度量、Christoffel、Riemann、Ricci、純量與 Einstein 的純函式。`compute_curvature(g, coords)` 回傳字典，鍵固定為 `coords`、`metric`、`inverse_metric`、`christoffel`、`riemann`、`ricci`、`scalar`、`einstein`。`lower_riemann` 只處理第一個指標的降指標，並使用同一度量與既定索引順序。`__init__.py` 只匯出公開 API；`__main__.py` 負責 `--example`、`--radius` 與 `--format`。

核心不要接受遠端字串後自行 `sympify`。呼叫端應先以 `sp.symbols` 建立符號，再傳入表達式。尺度 `A` 是常數符號，不放入 `coords`。座標域要寫在案例說明中：球面為 `0 < theta < pi, A > 0`，極座標為 `r > 0`。即使一般點的度量可逆，座標奇點仍可能使行列式消失。

## 分階段編碼方向

第一階段先完成核心資料流與索引慣例。每一步都保留 SymPy 精確式，不在 fixture 中使用浮點數。先驗證平直 Cartesian、極座標與 Minkowski 的曲率為零，再驗證球面的 Christoffel 與 \(2/A^2\)。雙線性求和應使用清楚的 `sum` 與明確索引，避免把矩陣列印邏輯混入計算。

第二階段接上 CLI。`json` 將非零張量項輸出為帶有 `indices` 與 `value` 的 record 陣列；`latex` 輸出可讀的公式。CLI 不應改變 API 的符號結果。範例命令如下：

```bash
python -m riemann_tensor --example sphere --radius 2 --format json
python -m riemann_tensor --example polar --format latex
```

第三階段維護回歸與整合邊界。回歸測試以舊版 Christoffel 公式作為基準，直接比較固定案例的符號結果。整合測試走過 API 到 CLI 的完整路徑，也執行 notebook，確認沒有互動輸入、殘留輸出或網路／kernel 安裝步驟。乾淨 wheel 安裝應在 CI 中驗證。建議分開執行：

```bash
python -m pytest -q tests/unit
python -m pytest -q tests/regression
python -m pytest -q tests/integration
```

## 尚未實作的延伸

目前不要在文件或 CLI 宣稱 Weyl、Kretschmann 或 Schwarzschild 已完成。未來可在四維以上加入 Weyl 張量；三維 Weyl 為零，二維則要先決定採用的「未定義」表示。Kretschmann 必須做完整度量縮併，不能只把 Riemann 分量平方後相加。Schwarzschild 案例也應同時檢查 Ricci 為零與 Riemann 非零。公式與 SymPy 的座標微分工具可參考 [SymPy diffgeom 官方文件](https://docs.sympy.org/latest/modules/diffgeom.html)。
