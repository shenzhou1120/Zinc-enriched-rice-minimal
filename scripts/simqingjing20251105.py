import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd

# Ensure scripts can be run directly from either project root or scripts folder.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))




from utils.utils import prepare_directory
from main import run, rice_daylength_dict, rice_flower_dict, prepare_config
from model.calricezn import cal_zn_conn_in_rice
import pprint

def get_simul_scenario(rice_type):
    """
    根据开花日期和稻米类型生成模拟日期策略
    模拟策略：开花前后三周，每隔一周或两周
    """
    flower_date = rice_flower_dict[rice_type]
    rice_daylength = rice_daylength_dict[rice_type]

    date_dict = {}

    for interval in [-3,-2,-1,0,1,2,3]:
        for w in [1, 2]:  # 每隔 1 周或 2 周
            base_date = flower_date + interval*7
            date2 = base_date + 7 * w
            date3 = base_date + 7 * 2 * w

            name = f"{interval}W-W{w}"

            # 如果任何一个日期超过生长周期，则跳过
            if any(d > rice_daylength for d in [base_date, date2, date3]):
                continue
            scenario_name = name
            date_dict[scenario_name] = [base_date, date2, date3]

    return date_dict


if __name__ == "__main__":
    rice_types_typical_fields = {
        'hhz':2,
        '99-25':8,
        'NJ9108':14
    }
        

    extract_list = []
    for rice_type,field_id  in rice_types_typical_fields.items():
        date_dict = get_simul_scenario(rice_type)
        print(date_dict)
        for name, date_list in date_dict.items():
            save_dir = f"scenario\\{rice_type}\\{name}"
            print(name)

            field_name = str(field_id)

            config = prepare_config(
                field_id=field_id,
                folder_name=save_dir,
                sprinkle_das=date_list
            )
            pprint.pprint(config)

            run(config)

            zn_df = pd.read_csv(os.path.join(
                save_dir, f"field{field_name}_zn_data.csv"))
            soil_df = pd.read_csv(os.path.join(
                save_dir, f"field{field_name}_soildata.csv"))
            solutedata_df = pd.read_csv(os.path.join(
                save_dir, f"field{field_name}_solute_uptake_data.csv"))

            erc = float(zn_df.iloc[-1, 4])
            cmr, cgl = cal_zn_conn_in_rice(allconc=erc, field=field_name)
            # 提取土壤锌浓度
            depth10conc = float(soil_df.iloc[2, -1])
            depth20conc = float(soil_df.iloc[7, -1])
            extract_list.append([rice_type, name, field_name,
                                cmr, cgl, depth10conc, depth20conc])
            
    extract_df = pd.DataFrame(extract_list)
    extract_df.columns = ["rice_type", "scenario",
                          'field', 'cmr', 'cgl', 'depth10conc', 'depth20conc']
    round_cols = ['cmr', 'cgl', 'depth10conc', 'depth20conc']
    extract_df[round_cols] = extract_df[round_cols].round(4)
    extract_df.to_csv(os.path.join(
        "scenario", f"extract_data.csv"), index=False)
