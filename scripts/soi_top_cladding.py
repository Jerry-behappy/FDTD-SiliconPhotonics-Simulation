"""在 PyLumerical MCP 打开的 SOI 工程中导入默认上包层材料。"""

from pathlib import Path

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / "references" / "2-1UM-SIO2.txt"
MATERIAL_NAME = "JNU_PECVD_1um_film"
SPEED_OF_LIGHT = 299_792_458.0
DEFAULT_FIT_RANGE_NM = (1450.0, 1650.0)


def _configure_low_order_fit(model, name, band_nm, tolerance):
    """固定材料拟合窗口，保留原光源、网格和时间步长。"""
    low, high = band_nm
    lo, hi = DEFAULT_FIT_RANGE_NM
    if not lo <= low <= high <= hi:
        # 其他工作波段用实际全带重新拟合，单点模式计算只用实测表。
        lo, hi = low, high
    settings = {
        "tolerance": float(tolerance),
        "max coefficients": 2,
        "make fit passive": 1,
        "improve numerical stability": 1,
        "imaginary weight": 1,
        "specify fit range": int(lo < hi),
    }
    if lo < hi:
        # 先扩展再收窄，兼容原拟合窗口与目标窗口不相交的已有工程。
        model.setmaterial(name, "specify fit range", 1)
        if lo * 1e-9 >= float(model.getmaterial(name, "wavelength max")):
            model.setmaterial(name, "wavelength max", hi * 1e-9)
        settings.update({"wavelength min": lo * 1e-9, "wavelength max": hi * 1e-9})
    for key, value in settings.items():
        model.setmaterial(name, key, value)
    for key, value in settings.items():
        actual = float(model.getmaterial(name, key))
        if not np.isclose(actual, value, rtol=1e-8, atol=0):
            raise RuntimeError(f"上包层参数 {key} 回读为 {actual}，预期 {value}")


def install_soi_top_cladding(model, wavelength_band_nm, *, name=MATERIAL_NAME, fit_tolerance=1e-7):
    """在 Layout 导入实测材料并设置低阶拟合。fit_tolerance=None 时保留既有拟合设置。"""
    if fit_tolerance is not None and (not np.isfinite(fit_tolerance) or fit_tolerance <= 0):
        raise ValueError("拟合容差必须为有限正数")
    table = np.loadtxt(SOURCE, skiprows=5)
    wavelength_nm, n, k = table.T
    low_nm, high_nm = wavelength_band_nm
    if not wavelength_nm[0] <= low_nm <= high_nm <= wavelength_nm[-1]:
        raise ValueError(f"所需波段 {(low_nm, high_nm)} nm 超出实测数据覆盖范围")
    if not np.isfinite(table).all() or np.any(np.diff(wavelength_nm) <= 0):
        raise ValueError("样品数据必须有限且波长严格递增")

    # Sampled data 使用 Hz 升序及复介电常数。
    frequency = SPEED_OF_LIGHT / (1e-9 * wavelength_nm[::-1])
    permittivity = (n[::-1] + 1j * k[::-1]) ** 2
    samples = np.column_stack((frequency, permittivity))
    if model.materialexists(name):
        loaded = np.asarray(model.getmaterial(name, "sampled data"))
        if loaded.shape != samples.shape or not np.allclose(loaded, samples, rtol=1e-12, atol=1e-12):
            raise ValueError(f"工程中已有同名但数据不同的材料 {name!r}，请指定唯一材料名")
    else:
        material = model.addmaterial("Sampled data")
        model.setmaterial(material, "name", name)
        model.setmaterial(name, "sampled data", samples)
    if fit_tolerance is not None:
        _configure_low_order_fit(model, name, (low_nm, high_nm), fit_tolerance)
    return name


def check_fdtd_cladding_fit(model, wavelength_band_nm, *, name=MATERIAL_NAME):
    """按完整源带宽核对 FDTD 色散，每隔至多 1 nm 取样，返回波长、材料库和拟合复折射率。"""
    low, high = map(float, wavelength_band_nm)
    source_wl, source_n, _ = np.loadtxt(SOURCE, skiprows=5).T
    if not source_wl[0] <= low < high <= source_wl[-1]:
        raise ValueError("FDTD 拟合窗口必须位于原始样品波段内，且起点小于终点")
    if model.getmaterial(name, "specify fit range"):
        fit_min = float(model.getmaterial(name, "wavelength min")) * 1e9
        fit_max = float(model.getmaterial(name, "wavelength max")) * 1e9
        if low < fit_min - 1e-6 or high > fit_max + 1e-6:
            raise ValueError("指定的材料拟合窗口未覆盖完整源带宽")
    wl = np.linspace(low, high, int(np.ceil(high - low)) + 1)
    freq = SPEED_OF_LIGHT / (wl * 1e-9)
    database = np.asarray(model.getindex(name, freq)).ravel()
    fitted = np.asarray(model.getfdtdindex(name, freq, freq[-1], freq[0])).ravel()
    for values in (database, fitted):
        if values.shape != wl.shape or not np.isfinite(values).all():
            raise ValueError("材料回读点数错误或存在无效值")
    if np.ptp(database.real) > 1e-6 and np.ptp(fitted.real) < 1e-10:
        raise ValueError("FDTD 将有色散的上包层拟合为常数，请检查材料及拟合窗口")
    if low >= 1500 and high <= 1600:
        # 只在已核验的近红外窗口执行精度检查，其他窗口另行评估。
        if np.max(np.abs(database.real - np.interp(wl, source_wl, source_n))) > 1e-7:
            raise ValueError("材料库与 1 µm 样品数据不一致")
        if np.max(np.abs(fitted.real - database.real)) > 1e-6 or np.max(np.abs(fitted.imag)) > 1e-7:
            raise ValueError("上包层时域拟合偏差超过参考阈值，请复查当前窗口的 n、k")
    return wl, database, fitted
