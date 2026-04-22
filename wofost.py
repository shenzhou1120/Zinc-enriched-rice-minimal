"""
PCSE / WOFOST 7.1 潜在生产：按品种运行一季水稻，返回逐日输出 DataFrame。
输入文件位于项目根目录下 crop_input/（与当前工作目录无关）。
"""

import sys
from pathlib import Path

import pandas as pd


# 从项目根或 scripts 目录直接运行时，保证能解析 crop_input 等路径
_CURRENT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = _CURRENT_DIR if (_CURRENT_DIR / "crop_input").exists() else _CURRENT_DIR.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

from pcse.base import ParameterProvider
from pcse.fileinput import (
    CABOFileReader,
    ExcelWeatherDataProvider,
    YAMLAgroManagementReader,
    YAMLCropDataProvider,
)
from pcse.models import Wofost71_PP
from pcse.util import WOFOST71SiteDataProvider

# ricetype -> (YAMLCropDataProvider 中的品种名, .agro 文件名)
_RICE_SETUP = {
    "hhz": ("huanghuazhan", "Rice_huanghuazhan_calendar.agro"),
    "99-25": ("Rice99_25", "Rice_99_25.agro"),
    "NJ9108": ("NJ_9108", "Rice_NJ9108_calendar.agro"),
}


def run_wofost(ricetype, day_length):
    """
    运行 WOFOST71_PP，若输出行数等于 day_length 则返回 DataFrame，否则打印提示并返回 None。
    """
    if ricetype not in _RICE_SETUP:
        raise ValueError(
            f"未知品种 {ricetype!r}，应为 {list(_RICE_SETUP)} 之一"
        )

    crop_key, agro_name = _RICE_SETUP[ricetype]
    data_dir = PROJECT_ROOT / "crop_input" / "pcse"
    cropfile_dir = PROJECT_ROOT / "crop_input" / "WOFOST_crop_parameters-master"

    cropdata = YAMLCropDataProvider(fpath=str(cropfile_dir))
    cropdata.set_active_crop("rice", crop_key)

    soilfile = data_dir / "ec3.soil"
    soildata = CABOFileReader(str(soilfile))
    sitedata = WOFOST71SiteDataProvider(WAV=50, CO2=360)
    parameters = ParameterProvider(
        cropdata=cropdata, soildata=soildata, sitedata=sitedata
    )

    agromanagement = YAMLAgroManagementReader(str(data_dir / agro_name))
    wdp = ExcelWeatherDataProvider(str(data_dir / "ycweather.xlsx"))

    wofsim = Wofost71_PP(parameters, wdp, agromanagement)
    wofsim.run_till_terminate()
    df = pd.DataFrame(wofsim.get_output())

    if df.shape[0] == day_length:
        return df
    print("day length wrong!", df.shape[0], day_length)
    return None


if __name__ == "__main__":
    ricetypes = [("hhz", 108), ("99-25", 147), ("NJ9108", 147)]
    for ricetype, day_length in ricetypes:
        print(f"Running {ricetype} with day_length={day_length}...")
        out = run_wofost(ricetype=ricetype, day_length=day_length)
        print(f"Result for {ricetype}:")
        print(out)
        print("="*40)
