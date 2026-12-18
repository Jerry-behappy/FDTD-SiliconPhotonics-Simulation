"""在 PyLumerical MCP 打开的 SOI 工程中导入默认上包层材料。"""

from pathlib import Path

import numpy as np

SOURCE = Path(__file__).resolve().parents[1] / "references" / "2-1UM-SIO2.txt"
MATERIAL_NAME = "JNU_PECVD_1um_film"
SPEED_OF_LIGHT = 299_792_458.0


def install_soi_top_cladding(model, wavelength_band_nm, *, name=MATERIAL_NAME, fit_tolerance=1e-7):
    """核对波段覆盖，在已打开的 Layout 中创建材料并返回材料名。"""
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
    # 已存在的同名材料也要更新，避免复用旧工程中 0.1 的宽松容差。
    if fit_tolerance is not None:
        model.setmaterial(name, "tolerance", float(fit_tolerance))
        if not np.isclose(float(model.getmaterial(name, "tolerance")), fit_tolerance,
                          rtol=1e-8, atol=0):
            raise RuntimeError("材料拟合容差回读不一致")
    return name


def check_fdtd_cladding_fit(model, wavelength_band_nm, *, name=MATERIAL_NAME):
    """按完整源带宽核对 FDTD 色散，每隔至多 1 nm 取样，返回波长、材料库和拟合复折射率。"""
    low, high = map(float, wavelength_band_nm)
    source_wl, source_n, _ = np.loadtxt(SOURCE, skiprows=5).T
    if not source_wl[0] <= low < high <= source_wl[-1]:
        raise ValueError("FDTD 拟合窗口必须位于原始样品波段内，且起点小于终点")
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
