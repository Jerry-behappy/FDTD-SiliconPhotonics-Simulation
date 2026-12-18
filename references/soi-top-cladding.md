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

## 1500–1600 nm 的 3D FDTD 色散回读

[拟合数据 CSV](soi-pecvd-fdtd-1500-1600.csv) 包含两端在内的 101 个整数波长点。使用 Lumerical 2025 R1 的 Sampled data 材料，在空白材料工程中拟合并独立重开回读，未运行器件求解。拟合频率下限为 c / 1600 nm，上限为 c / 1500 nm。设定 tolerance 为 `1e-7`、max coefficients 为 6、imaginary weight 为 1，开启 make fit passive 和 improve numerical stability，关闭 specify fit range。

| 波长 (nm) | 材料库 n | FDTD 拟合 n |
|---:|---:|---:|
| 1500 | 1.463021 | 1.463020901 |
| 1550 | 1.462906 | 1.462905878 |
| 1600 | 1.462801 | 1.462801335 |

- `wavelength_nm` 是回读波长。`database_n` 来自 getindex，`fit_n` 和 `fit_k` 来自 getfdtdindex。`delta_n` 为 fit_n 减 database_n。
- `sample_nm`、`sample_n`、`sample_k` 仅在对应行附上原表中邻近的实测点，保留原始波长精度。共 21 个实测点，其余行留空。
- 在这 101 点上，折射率最大绝对偏差为 5.61 × 10⁻⁷（1575 nm），均方根偏差为 2.10 × 10⁻⁷。原始 k 为 0，拟合的最大 |k| 为 7.62 × 10⁻⁹。拟合容差是软件设置，实际误差以回读为准。

### 使用和复核

原始 TXT 仍是材料输入。CSV 用于核对，避免用已拟合的数据再次拟合。以下代码在 PyLumerical MCP 的 FDTD Layout 会话内执行。先确定实际源带宽，使用米转纳米后的端点，避免浮点舍入把整数波长变成额外采样点。

```python
from soi_top_cladding import install_soi_top_cladding, check_fdtd_cladding_fit

band_nm = tuple(round(float(model.getglobalsource("wavelength " + edge)) * 1e9, 8)
                for edge in ("start", "stop"))
material = install_soi_top_cladding(model, band_nm)
wl_nm, n_database, n_fdtd = check_fdtd_cladding_fit(model, band_nm, name=material)
```

导入函数对新建和已有的同名材料默认设置 `fit_tolerance=1e-7`。只读检查已求解工程时直接使用检查函数，避免改写材料。需要保留既有容差或使用不支持该属性的模式求解器时，显式传入 `fit_tolerance=None`。MODE/FDE/EME 使用原始材料数据，varFDTD 还要核对有效材料拟合。

改变源带宽会改变拟合结果。用实际完整源带宽重新回读和记录；若有自定义材料拟合范围，先核对其设置。检查函数对 1500–1600 nm 内的窗口采用最大 |Δn| ≤ 10⁻⁶、最大 |k| ≤ 10⁻⁷ 的复核阈值，超出时检查设置并报告。其他波段按实际误差评估，不外推本表。
