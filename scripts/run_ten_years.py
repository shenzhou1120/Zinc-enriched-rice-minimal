# 重复模拟十年的施锌情景

import os
import sys
from pathlib import Path
import numpy as np
import pandas as pd

# Ensure scripts can be run directly from either project root or scripts folder.
PROJECT_ROOT = Path(__file__).resolve().parents[1]
if str(PROJECT_ROOT) not in sys.path:
    sys.path.insert(0, str(PROJECT_ROOT))


from utils.utils import prepare_directory, read_nodinf_out, cal_massconc
from main import run, rice_daylength_dict, rice_flower_dict, prepare_config
from model.calricezn import cal_zn_conn_in_rice
import pprint


if __name__ == "__main__":
    simul_years = 10
    main_save_dir = "Repeated_simul_exp_1"
    for year in range(1, 11):
        save_dir = os.path.join(main_save_dir, f"Year_{year}")

        # 使用田块 14
        field_id = 1

        # 第一年 一切正常，但第二年开始继承第一年的土壤并且重新施锌
        if year == 1:
            config = prepare_config(
                field_id=field_id,
                folder_name=save_dir,
                background_soilzn=np.full(101, fill_value=73.33)
            )
            pprint.pprint(config)

            run(config)
            pass
        # else:
        #     config = prepare_config(
        #         field_id=field_id,
        #         folder_name=save_dir,
        #     )
        #     # 读取上一年最后一天的土壤数据，转化为浓度
        #     last_year_last_day_nofinf_path = os.path.join(
        #         main_save_dir, f"Year_{year-1}", str(
        #             config["day_length"]), "Nod_Inf.out"
        #     )
        #     nodes_out_df = read_nodinf_out(last_year_last_day_nofinf_path)
        #     theta = nodes_out_df.iloc[:, 3].to_numpy()
        #     h = nodes_out_df.iloc[:, 2].to_numpy()
        #     liquid_c = nodes_out_df.iloc[:, 11].to_numpy()
        #     sorbed_c = nodes_out_df.iloc[:, 12].to_numpy()

        #     total_zn = cal_massconc(theta, liquid_c, sorbed_c)

        #     config = prepare_config(
        #         field_id=field_id,
        #         folder_name=save_dir,
        #         background_soilzn=total_zn
        #     )
        #     pprint.pprint(config)

        #     run(config)
