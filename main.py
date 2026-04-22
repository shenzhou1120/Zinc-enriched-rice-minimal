
import os
import sys
import time
from pathlib import Path
import numpy as np
import pandas as pd
from tqdm import tqdm
from datetime import datetime
from dataclasses import dataclass
import pprint

# Ensure scripts can be run directly from either project root or scripts folder.
_CURRENT_DIR = Path(__file__).resolve().parent
PROJECT_ROOT = _CURRENT_DIR if (_CURRENT_DIR / "crop_input").exists() else _CURRENT_DIR.parent
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))

import wofost
from utils.utils import prepare_directory, get_fieldinfo, initial_soil, \
    run_hydrus, get_output, cal_massconc, read_sumZnbot, get_intial_conc\

import model.znuptrantwo as znuptrantwo
from  model.calricezn import cal_zn_conn_in_rice


trasplant_date = datetime(2020, 5, 30)

hhz_flower_date = datetime(2020, 7, 27)  # 59
n9925_flower_date = datetime(2020, 8, 8)  # 71
nj9108_flower_date = datetime(2020, 8, 10)  # 73

hhz_dat = (hhz_flower_date-trasplant_date).days + 1
n9925_dat = (n9925_flower_date-trasplant_date).days + 1
nj9108_dat = (nj9108_flower_date-trasplant_date).days + 1

km_dict = {
    'hhz':  0.003,
    '99-25': 0.008,
    'NJ9108': 0.008
}
rice_flower_dict = {
    'hhz': hhz_dat,
    '99-25': n9925_dat,
    'NJ9108': nj9108_dat
}
rice_daylength_dict = {
    'hhz': 108,
    '99-25': 147,
    'NJ9108': 147
}
zn_fertilizer_eff = {  # 不同锌肥种类的利用效率
    "znso4_eff": 0.13,
    "edtazn_eff": 0.05,
    "sazn_eff": 0.23
}
hydrus_config = {
    "Diffus": 100,
    "Disp": 10,
    "Kd": 120,
    "yita": 0.012,
    "alpha": 0.62,
}


def get_foliar_zn_fer(field: str):
    if field == '15':
        return "edtazn_eff"
    if field == '16':
        return "sazn_eff"
    else:
        return "znso4_eff"


def calculate_sprinkle(day, sprinkle_days, abseff):
    if day in sprinkle_days:
        return 70 * (1 - abseff) * 1000 / (666.67 * 10000)
    return 0


@dataclass
class DayResult:  # 需要进一步 研究一下要存储的是哪些数据
    """
    out["moisture"], out["liquid_conc"], out["solid_conc"]
    """
    day: int  # 日期
    solute_uptake: float
    moisture: list
    liquid_conc: list
    solid_conc: list
    organ_znconc: list  # 器官锌浓度数据
    min_zn_inrice: float
    max_zn_inrice: float
    zn_actual: float
    sumZnbot: float
    sumZnbotsum: float


def prepare_config(
    field_id,
    **kwargs
):
    """
    'Diffus', 'Disp', 'Kd', 'yita', 'alpha', 'folder_name', 
    'rice_type', 'soil_zn', 'sprinkle_zn', 'sprinkle_das', 
    'day_length', 'Km', 'foliar_zn_fer', 'abseff', 'soil_zn_background'
    """
    config = {}
    config['field_id'] = field_id
    config['field_name'] = str(field_id)

    # soil
    config.update(hydrus_config)
    config['background_soilzn']=np.full(101, fill_value=73.33)

    # crop

    field_info = get_fieldinfo(field=config['field_name'])
    config.update(field_info)

    Km = km_dict[config["rice_type"]]
    day_length = rice_daylength_dict[config["rice_type"]]
    foliar_zn_fer = get_foliar_zn_fer(config['field_name'])
    foliar_zn_fer_eff = zn_fertilizer_eff[foliar_zn_fer]
    config.update({
        "day_length": day_length,
        "foliar_zn_fer": foliar_zn_fer,
        "Km": Km,
        "abseff": foliar_zn_fer_eff
    })

    config["folder_name"] = f"ZRTM-field_{field_id}"

    config.update(kwargs)
    return config


def run(config, **kwargs):
    """
    config = prepare_config(
        field_id=field,
        sprinkle_das=sprinkle_das
    )
    # ===== 配置参数 =====
    # "field"
    # 'Diffus', 'Disp', 'Kd', 'yita', 'alpha', 'folder_name',
    # 'rice_type', 'soil_zn', 'sprinkle_zn', 'sprinkle_das',
    # 'day_length', 'Km', 'foliar_zn_fer', 'abseff'

    """
    config.update(kwargs)

    field = config["field_id"]

    # ===== 创建hydrus文件夹 =====
    prepare_directory(config["folder_name"])

    # ===== 水稻作物数据 =====
    rice_data = wofost.run_wofost(ricetype=config["rice_type"],
                                  day_length=config["day_length"])

    # ===== 建立锌吸收的类 =====
    zn_rice = znuptrantwo.Zninrice(
        ricetype=config["rice_type"],
        ricedata=rice_data,
        day_length=config["day_length"],
    )

    # 开始运行
    results = []
    sumZnbotsum = 0
    for i in tqdm(range(config["day_length"])):
        day = i + 1
        sprinkle_zn_today = calculate_sprinkle(
            day, config["sprinkle_das"], config["abseff"]
        )

        zn_rice.run_oneday1()
        croot = zn_rice.cal_croot() / 10e8  # 潜在吸锌量
        initial_soil(
            rice_data=rice_data,
            croot=croot,
            day=day,
            rice_type=config["rice_type"],
            soil_zn=config["soil_zn"],
            DisperL=config["Diffus"],
            DifW=config["Disp"],
            Ks=config["Kd"],
            yita=config["yita"],
            Alfa=config["alpha"],
            Km=config["Km"],
            hydrus_dir=config["folder_name"],
            sprinkle_zn_today=sprinkle_zn_today,
            soil_zn_background_arr=config["background_soilzn"]
        )

        run_hydrus(filedir=config["folder_name"], day=day)
        time.sleep(0.02)
        calc_file = os.path.join(
            config["folder_name"], str(day), "H1D_CALC.EXE ")
        os.remove(calc_file)  # 运行完以后删除  H1D_CALC.EXE

        # 运行完毕以后提取结果 需要提取的结果有：
        # 每天各土壤深度的溶液、固相、总土壤浓度；每天植物对锌的吸收量
        out = get_output(filedir=config["folder_name"], day=day)

        solute_uptake = float(out["solute_uptake"])
        if day in config["sprinkle_das"]:
            zn_rice.ZALF += 70 * config["abseff"] * 1000 * 15

        zn_rice.update_ZUN(solute_uptake)
        zn_rice.run_oneday2()
        organ_znconc = [
            zn_rice.day, zn_rice.ZRTC, zn_rice.ZSTC, zn_rice.ZLFC, zn_rice.ZERC,
            zn_rice.ZART, zn_rice.ZAST, zn_rice.ZALF, zn_rice.ZAER,
            zn_rice.TZDMI, zn_rice.TZDMX, zn_rice.ZU
        ]
        # -------------锌-------------------
        # 锌最小需求量
        min_zn_inrice = zn_rice.MIZRT * rice_data.loc[i, 'WRT'] + \
            zn_rice.MIZST * rice_data.loc[i, 'WST'] + \
            zn_rice.MIZLF * rice_data.loc[i, 'WLV'] + \
            zn_rice.MIZER * rice_data.loc[i, 'TWSO']
        # 锌最大需求量
        max_zn_inrice = zn_rice.MXZRT * rice_data.loc[i, 'WRT'] + \
            zn_rice.MXZST * rice_data.loc[i, 'WST'] + \
            zn_rice.MXZLF * rice_data.loc[i, 'WLV'] + \
            zn_rice.MXZER * rice_data.loc[i, 'TWSO']
        # 锌实际量
        zn_actual = zn_rice.ZART + zn_rice.ZAST + zn_rice.ZALF + zn_rice.ZAER
        # 下边界的流出锌量
        sumZnbot = read_sumZnbot(config["folder_name"], day)
        sumZnbotsum += sumZnbot
        results.append(DayResult(day, solute_uptake, out["moisture"],
                                 out["liquid_conc"],
                                 out["solid_conc"], organ_znconc,
                                 min_zn_inrice, max_zn_inrice, zn_actual,
                                 sumZnbot, sumZnbotsum))

    # -----------------收集画图的数据----------------------
    rice_data.to_csv(os.path.join(
        config["folder_name"], f"field{field}_cropdata.csv"), index=False)

    # ==== 根系溶质吸收 =====
    solute_df = pd.DataFrame(
        [{"day": r.day, "solute_uptake": r.solute_uptake} for r in results])
    solute_df["all_solute_uptake"] = solute_df["solute_uptake"].cumsum()
    solute_df.to_csv(os.path.join(
        config["folder_name"], f"field{field}_solute_uptake_data.csv"), index=False)

    # ===== 土壤浓度数据 =====
    initial_conc = get_intial_conc(filedir=config["folder_name"])
    all_conc_df_list = [pd.DataFrame({
        "Conc": initial_conc[0],
        "SConc": initial_conc[1],
        "Moisture": initial_conc[2],
        "day": [0]*101,
        "depth": list(range(0, 301, 3))
    })]
    for day, r in enumerate(results):
        all_conc_df_list.append(pd.DataFrame({
            "Conc": r.liquid_conc,
            "SConc": r.solid_conc,
            "Moisture": r.moisture,
            "day": [r.day]*101,
            "depth": list(range(0, 301, 3))
        }))
    all_conc_df = pd.concat(all_conc_df_list).reset_index(drop=True)
    all_conc_df["allconc"] = cal_massconc(theta=all_conc_df["Moisture"],
                                          liquid_c=all_conc_df["Conc"],
                                          sorbed_c=all_conc_df["SConc"])
    all_conc_df.to_csv(os.path.join(
        config["folder_name"], f"field{field}_soildata.csv"), index=False)

    # -----------------------收集水稻吸锌的数据-----------------------------
    zn_content_df = pd.DataFrame([{
        "day": r.day,
        "min_zn_inrice": r.min_zn_inrice,
        "max_zn_inrice": r.max_zn_inrice,
        "zn_actual": r.zn_actual
    } for r in results])
    zn_content_df.to_csv(os.path.join(
        config["folder_name"], f"field{field}_zn_content_data.csv"), index=False)

    organ_znconc_df = pd.DataFrame([r.organ_znconc for r in results],
                                   columns=['day', 'ZRTC', 'ZSTC', 'ZLFC', 'ZERC',
                                            'ZART', 'ZAST', 'ZALF', 'ZAER', 'TZDMI',
                                            'TZDMX', 'ZU'])
    organ_znconc_df.to_csv(os.path.join(
        config["folder_name"], f"field{field}_zn_data.csv"), index=False)

    # 下边界锌流出数据
    sumZnbot_df = pd.DataFrame([{
        "day": r.day,
        "sumZnbot": r.sumZnbot,
        "sumZnbotsum": r.sumZnbotsum
    } for r in results])
    sumZnbot_df.to_csv(os.path.join(
        config["folder_name"], f"field{field}_sumZnbotdata.csv"), index=False)


class PanicleZn:
    def __init__(self):
        self.extract_list = []
        self.extract_df = None

    def add_info(self, result):
        self.extract_list.append(result)

    def export(self, save_path):
        extract_df = pd.DataFrame(self.extract_list)
        extract_df.columns = ["rice_type", "scenario",
                              'field', 'cmr', 'cgl', 'depth10conc', 'depth20conc']
        round_cols = ['cmr', 'cgl', 'depth10conc', 'depth20conc']
        extract_df[round_cols] = extract_df[round_cols].round(4)
        extract_df.to_csv(save_path, index=False)


if __name__ == '__main__':
 
    main_folder = os.path.join("results", "Field_exp_simulations")
    p_zn = PanicleZn()
    for i in range(2, 3):
        print(f"Field {i}")
        field_name = str(i)
        field_save_dir = os.path.join(main_folder, f"Field_{i}")

        config = prepare_config(
            field_id=i,
            folder_name=field_save_dir
        )
        pprint.pprint(config)

        run(config)

        zn_df = pd.read_csv(os.path.join(
            field_save_dir, f"field{i}_zn_data.csv"))
        soil_df = pd.read_csv(os.path.join(
            field_save_dir, f"field{i}_soildata.csv"))
        solutedata_df = pd.read_csv(os.path.join(
            field_save_dir, f"field{i}_solute_uptake_data.csv"))

        erc = float(zn_df.iloc[-1, 4])
        cmr, cgl = cal_zn_conn_in_rice(allconc=erc, field=field_name)
        # 提取土壤锌浓度
        depth10conc = float(soil_df.iloc[2, -1])
        depth20conc = float(soil_df.iloc[7, -1])

        name = "a"
        p_zn.add_info([config['rice_type'], name, field_name,
                       cmr, cgl, depth10conc, depth20conc])
    p_zn.export(os.path.join(
        main_folder, f"extract_data.csv"))
