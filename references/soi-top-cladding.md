# SOI 上包层 PECVD SiO₂ 材料数据

后续 SOI 仿真默认使用 [1 µm PECVD SiO₂ 样品原始色散表](2-1UM-SIO2.txt) 建立上包层材料。原始文件包含 341 行波长（nm）、实部折射率 (n) 和消光系数 (k)，范围为约 300–2000 nm。SHA-256 为 `932a6f67390bc4de4210ae0683cccac34eedb972bfa15972247ead078bd2637c`。

| 波长（nm） | (n) | (k) |
|---:|---:|---:|
| 1520 | 1.462974 | 0 |
| 1550 | 1.462906 | 0 |
| 1580 | 1.462842 | 0 |

1 µm 是材料样品厚度。器件上包层几何厚度取设计或工艺值。由同一步沉积填充的浅槽和全刻蚀槽使用相同材料。BOX、硅芯和衬底分别按项目层叠取值。用户明确指定其他上包层材料或对照工况时，按该工况执行。

## 在 Lumerical 中应用与复核

1. 通过 PyLumerical MCP 打开目标 Layout，在 `execute_python_code` 中取得会话句柄。将本技能的 `scripts` 路径加入 `sys.path`，导入 `soi_top_cladding.install_soi_top_cladding`。以完整求解波段（FDTD 包含源的实际带宽）调用 `material = install_soi_top_cladding(model, (low_nm, high_nm))`。脚本将原始波长转换为升序频率，以 `(n + 1j*k)**2` 写入 `Sampled data`。若计划波段超出样品覆盖范围，核对其他适用材料数据来源。
2. 给模型实际的上包层及同一步沉积填充对象赋值 `model.setnamed(object_name, "material", material)`。回读各对象的材料名称及几何边界。显式槽填充对象还需核对材料优先级。
3. 使用 `model.getindex(material, frequencies_hz)` 回读至少波段首、中、末三个点的 (n,k)，与实测表在目标波段对照。FDTD 另外按实际源频率范围调用 `getfdtdindex`，检查带内拟合误差并记录；varFDTD 还需检查有效材料拟合。将材料名称、数据哈希、波段和实际拟合误差写入项目记录。

## 默认低阶色散拟合

对 PECVD 上包层及同材料填槽使用同一份原始实测 TXT。以下设置适用于包含在 1450–1650 nm 内的工作波段。导入脚本会设置并回读新建或已有同名材料的拟合参数。

| Sampled data 属性 | 默认设置 |
|---|---|
| specify fit range | 开启 |
| wavelength min / max | 1450 / 1650 nm |
| max coefficients | 2 |
| tolerance | 1e-7 |
| make fit passive / improve numerical stability | 均开启 |
| imaginary weight | 1 |

固定的是材料拟合窗口。光源、监视器、网格和时间步长保持各项目设置。如果完整源带宽超出此窗口，导入函数按实际带宽做低阶重拟合，需另行核验误差和稳定性。单点模式计算直接采用实测材料库数据。若用户要求沿用工程原有拟合设置，可传入 `fit_tolerance=None`。仅查看已求解工程时使用只读检查函数。

### FDTD 使用示例

以下代码在 PyLumerical MCP 已打开的 Layout 中执行。若光源覆盖全局设置，按实际光源的起止波长传参。MODE/FDE/EME 使用同一实测表，varFDTD 还需检查有效材料拟合。

```python
from soi_top_cladding import install_soi_top_cladding, check_fdtd_cladding_fit

band_nm = tuple(round(float(model.getglobalsource("wavelength " + edge)) * 1e9, 8)
                for edge in ("start", "stop"))
material = install_soi_top_cladding(model, band_nm)
wl_nm, n_database, n_fdtd = check_fdtd_cladding_fit(model, band_nm, name=material)
```

在工作副本上把材料赋给实际包层和填槽对象。保存并独立重开后核对对象赋值、拟合参数、各波长 n 和 k。对 1500–1600 nm 内的窗口，脚本检查最大 |Δn| ≤ 10⁻⁶、最大 |k| ≤ 10⁻⁷，并检查是否误拟合为常数。超出该范围时应在实际波段重新评估。

### 参考数据与验证范围

[低阶拟合 CSV](soi-pecvd-fdtd-1500-1600.csv) 来自 Lumerical 2025 R1 中独立重开的 14 槽器件工程，供复核使用。保留 1500–1600 nm 每 1 nm 的 101 个回读点，不把 CSV 再作为拟合输入。

| 波长 (nm) | 材料库 n | 低阶拟合 n |
|---|---:|---:|
| 1500 | 1.463021 | 1.463020994 |
| 1550 | 1.462906 | 1.462905910 |
| 1600 | 1.462801 | 1.462801538 |

- `wavelength_nm` 是回读波长。`database_n` 来自 getindex，`fit_n` 和 `fit_k` 来自 getfdtdindex。`delta_n` 为 fit_n 减 database_n。
- `sample_nm`、`sample_n`、`sample_k` 对应原表的 21 个实测点，保留实测波长精度，其他行留空。
- 101 点最大绝对偏差为 5.38 × 10⁻⁷（1600 nm），均方根偏差为 2.21 × 10⁻⁷，最大 |k| 为 3.31 × 10⁻¹¹。1520–1580 nm 内最大绝对偏差为 4.71 × 10⁻⁷。

14 槽工程曾在最大系数数目为 6 时出现时域发散。低阶方案在槽区 30/10/10 nm 网格、时间步长系数 0.75 和标准 8 层 PML 下正常关断，原生结果重开复核通过。这些数值设置仅描述该算例。其他器件独立检查场能量衰减、日志、输出功率及收敛性。若日志报告场发散，即使出现完成标记也应排除该结果。
