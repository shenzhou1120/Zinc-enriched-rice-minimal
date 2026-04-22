import os
from pathlib import Path
import sympy
import math
import shutil
import subprocess
import numpy as np
import pandas as pd
from shutil import copyfile

import numpy as np
from functools import wraps
import inspect

PROJECT_ROOT = Path(__file__).resolve().parents[1]


def ensure_float_arrays(*param_names):
    """装饰器：确保指定参数转换为 float numpy arrays"""
    def decorator(func):
        @wraps(func)
        def wrapper(*args, **kwargs):
            # 获取函数参数
            sig = inspect.signature(func)
            bound_args = sig.bind(*args, **kwargs)
            bound_args.apply_defaults()

            # 转换指定参数
            for param_name in param_names:
                if param_name in bound_args.arguments:
                    data = bound_args.arguments[param_name]
                    if isinstance(data, (list, tuple)):
                        bound_args.arguments[param_name] = np.array(
                            data, dtype=float)
                    elif isinstance(data, np.ndarray):
                        bound_args.arguments[param_name] = data.astype(float)

            return func(*bound_args.args, **bound_args.kwargs)
        return wrapper
    return decorator


def prepare_directory(file_dir):
    """清理并创建目录"""
    if os.path.exists(file_dir):
        shutil.rmtree(file_dir)
    os.makedirs(file_dir)


def get_fieldinfo(field: str):
    """根据田块编号返回相关参数信息。"""
    field_info = {
        '1':  {'rice_type': 'NJ9108', 'soil_zn': 0, 'sprinkle_zn': True,  'sprinkle_das': [80, 86, 92]},
        '2':  {'rice_type': 'hhz',    'soil_zn': 3, 'sprinkle_zn': True,  'sprinkle_das': [73, 79, 87]},
        '3':  {'rice_type': 'hhz',    'soil_zn': 2, 'sprinkle_zn': True,  'sprinkle_das': [73, 79, 87]},
        '4':  {'rice_type': 'hhz',    'soil_zn': 0, 'sprinkle_zn': False, 'sprinkle_das': [0, 0, 0]},
        '5':  {'rice_type': 'hhz',    'soil_zn': 1, 'sprinkle_zn': True,  'sprinkle_das': [74, 79, 87]},
        '6':  {'rice_type': 'hhz',    'soil_zn': 0, 'sprinkle_zn': True,  'sprinkle_das': [73, 79, 87]},
        '7':  {'rice_type': '99-25',  'soil_zn': 0, 'sprinkle_zn': False, 'sprinkle_das': [0, 0, 0]},
        '8':  {'rice_type': '99-25',  'soil_zn': 3, 'sprinkle_zn': True,  'sprinkle_das': [74, 81, 91]},
        '9':  {'rice_type': '99-25',  'soil_zn': 2, 'sprinkle_zn': True,  'sprinkle_das': [74, 81, 91]},
        '10': {'rice_type': 'NJ9108', 'soil_zn': 0, 'sprinkle_zn': False, 'sprinkle_das': [0, 0, 0]},
        '11': {'rice_type': '99-25',  'soil_zn': 1, 'sprinkle_zn': True,  'sprinkle_das': [75, 82, 91]},
        '12': {'rice_type': '99-25',  'soil_zn': 0, 'sprinkle_zn': True,  'sprinkle_das': [75, 82, 92]},
        '13': {'rice_type': 'NJ9108', 'soil_zn': 3, 'sprinkle_zn': False, 'sprinkle_das': [0, 0, 0]},
        '14': {'rice_type': 'NJ9108', 'soil_zn': 3, 'sprinkle_zn': True,  'sprinkle_das': [80, 86, 92]},
        '15': {'rice_type': 'NJ9108', 'soil_zn': 3, 'sprinkle_zn': True,  'sprinkle_das': [80, 86, 92]},
        '16': {'rice_type': 'NJ9108', 'soil_zn': 3, 'sprinkle_zn': True,  'sprinkle_das': [80, 86, 92]},
        '17': {'rice_type': 'NJ9108', 'soil_zn': 2, 'sprinkle_zn': True,  'sprinkle_das': [80, 86, 92]},
    }

    if field not in field_info:
        raise ValueError(f"未知的田块编号: {field}")

    return field_info[field]


def read_nodinf_out(file_path):
    # 从前一天的数据中获得浓度 需要更新的是 水势、根系、Conc、SConc
    start_line = 123
    end_line = 224
    nodes_out_df = pd.read_csv(
        file_path,
        sep='\s+',  # 使用空白字符分隔
        skiprows=122,           # 跳过前122行
        nrows=end_line - start_line,  # 读取的行数
        header=None,            # 无列头
        encoding='utf-8'
    )
    return nodes_out_df


def cal_initial_zn_conc1(soil_zn, theta, Kd, yita):
    """
    计算 Zn 的初始溶液浓度和吸附浓度。

    参数:
        soil_zn : 土壤初始锌浓度 (mg/kg)
        theta   : 田间持水量 (无量纲)
        Kd      : 分配系数
        yita    : 吸附非线性参数

    返回:
        sorbed_c, liquid_c : 分别为吸附相与溶液相的 Zn 浓度
    """
    rho_b = 1.45        # 土壤体积密度 g/cm³ (即 kg/L)
    correction = 73.33  # 固定质量浓度基准值
    soil_depth = 21        # 土层深度 (cm)

    # 1ha = 10e04 m2
    # 15 * 10e6 mg = 0.15* 10e08
    # 1.45 * 10e3 kg / m3 * 0.21 m * 10e04 m2 = 1.45 * 21 * 10e3 * 10e-2 * 10e04 * 10e-8 = 1.45 * 21 * 10e-3
    mass_conc = correction + soil_zn * \
        (0.15/(soil_depth*1.45/1000))  # 4.926108374384237
    v_conc = mass_conc * rho_b / 1000  # 转为体积浓度 (mg/L)
    c = sympy.symbols('c')
    liquid_c = sympy.solve(theta * c + rho_b * Kd * c /
                           (1 + yita * c) - v_conc, c)[1]
    sorbed_c = rho_b * Kd * liquid_c / (1 + yita * liquid_c)
    return float(sorbed_c), float(liquid_c)


def cal_massconc(theta, liquid_c, sorbed_c):
    massconc = theta * liquid_c * 1000 / 1.45 + sorbed_c * 1000 / 1.45
    return massconc


def water_extraction(z, lr, lrs):
    """
    Root water absorption distribution function
    :param z:Depth from surface
    :param lr:root length
    :param lrs:The depth at which roots begin to grow
    :return:root uptake water distribution in depth z
    """
    rootdepth1 = lrs + 0.2 * lr
    root_max_depth = lrs + lr

    bz = -9999.
    if z < 0:
        print("z must set >=0")

    elif 0 <= z < lrs:
        bz = 0
    elif lrs <= z <= rootdepth1:
        bz = 5 / (3 * lr)
    elif rootdepth1 < z <= root_max_depth:
        bz = -25 * (z - lrs) / (12 * lr * lr) + 25 / (12 * lr)
    else:
        bz = 0
    return bz


def cal_root_uptake_index(rice_data, day, total_length=101):
    """
    根据水稻根深计算根系吸水指数分布。

    参数:
        rice_data    : pandas.DataFrame, 含有根深信息(第10列)
        day          : 天数 (行号索引从1开始)
        total_length : 输出数组总长度，默认101

    返回:
        numpy.array 长度为 total_length 的根系吸水指数（归一化）
    """

    depth_unit = 3        # 每段根系间隔 (cm)
    start_depth = 9       # 根开始深度 (cm)
    first_node_start = 12  # 第一个额外节点的深度
    current_depth = rice_data.iloc[day - 1, 9]

    # 计算节点数（去掉最浅的三段）
    node_num = math.ceil(current_depth / depth_unit) - \
        math.ceil(start_depth / depth_unit)
    # 根的实际伸深（按3cm取整+补9cm）
    root_depth = node_num * depth_unit + start_depth
    # 构造节点深度列表
    input_node_list = [start_depth] + [first_node_start +
                                       depth_unit * i for i in range(node_num)]
    # 计算吸水指数（前3cm设为0）
    uptake_values = [0, 0, 0] + [
        round(water_extraction(z=d, lr=root_depth -
              start_depth, lrs=start_depth), 8)
        for d in input_node_list
    ]
    # 用 np.pad 补齐到 total_length
    uptake_array = np.pad(
        uptake_values, (0, total_length - len(uptake_values)), 'constant')
    # 归一化（防除零）
    max_val = np.max(uptake_array)
    if max_val > 0:
        uptake_array = uptake_array / max_val
    return uptake_array


def get_lai(rice_data, day):
    lai = rice_data.iloc[day - 1, 2]
    return lai


def get_boundary_con(day, rice_type, rice_data, croot):
    """
    return boundary_con = {
        "prec": prec,
        "pet": pet,
        "hcrita": hcrita,
        "lai": LAI,
        "gwl": gwl,
        "ctop": ctop,
        "cbot": croot
    }
    """
    boundary_con_path = PROJECT_ROOT / "field_obs" / "boundary_condition.csv"
    boundary_con = pd.read_csv(boundary_con_path, encoding='gbk')
    if rice_type == 'hhz':
        prec = boundary_con.iloc[day - 1, 24]
        pet = boundary_con.iloc[day - 1, 14]
        hcrita = boundary_con.iloc[day - 1, 6]
        LAI = get_lai(rice_data, day)
        gwl = boundary_con.iloc[day - 1, 7]
        ctop = boundary_con.iloc[day - 1, 8]

    if rice_type == '99-25':
        prec = boundary_con.iloc[day - 1, 25]
        pet = boundary_con.iloc[day - 1, 15]
        hcrita = boundary_con.iloc[day - 1, 6]
        LAI = get_lai(rice_data, day)
        gwl = boundary_con.iloc[day - 1, 7]
        ctop = boundary_con.iloc[day - 1, 9]

    if rice_type == 'NJ9108':
        prec = boundary_con.iloc[day - 1, 26]
        pet = boundary_con.iloc[day - 1, 16]
        hcrita = boundary_con.iloc[day - 1, 6]
        LAI = get_lai(rice_data, day)
        gwl = boundary_con.iloc[day - 1, 7]
        ctop = boundary_con.iloc[day - 1, 10]

    boundary_con = {
        "prec": prec,
        "pet": pet,
        "hcrita": hcrita,
        "lai": LAI,
        "gwl": gwl,
        "ctop": ctop,
        "cbot": croot
    }
    return boundary_con


@ensure_float_arrays('h_list', 'root_uptake_list', 'conc_list', 'sconc_list')
def update_profile_dat(
        file_path,
        h_list: list,  # ??? 土壤水
        root_uptake_list: list,  # 归一化指数
        conc_list: list,  # 液相浓度
        sconc_list: list  # 固相浓度
):
    """
    file_path PROFILE_DAT path

    """
    with open(file_path, 'r') as f:
        flist = f.readlines()

    start_line, end_line = 5, 106
    for depth in range(start_line, end_line):
        cols = flist[depth].split()
        new_idx = depth - start_line

        # 更新需要的列
        if h_list is not None:
            cols[2] = f"{float(h_list[new_idx]):.6e}"  # ??? 土壤水

        # 重建行字符串
        flist[depth] = (
            f"{int(cols[0]):5d}"
            f"{float(cols[1]):14.6e}"
            f"{float(cols[2]):14.6e}"
            f"{int(cols[3]):5d}"
            f"{int(cols[4]):5d}"
            f"{root_uptake_list[new_idx]:14.6e}"
            f"{float(cols[6]):14.6e}"
            f"{float(cols[7]):14.6e}"
            f"{float(cols[8]):14.6e}"
            f"{float(cols[9]):14.6e}"
            f"{conc_list[new_idx]:14.6e}"
            f"{sconc_list[new_idx]:14.6e}"
            + "\n"
        )
    # 写回文件
    with open(file_path, 'w') as f:
        f.writelines(flist)


def cal_soil_conc(
    foliar_zn,
    soil_zn,
    mode,  # 必须是 "mass_balance" 或 "direct_add"

    soil_zn_background=None,   # 固定质量浓度基准值

    theta_array=None,
    liquid_c=None,
    sorbed_c=None,

    Kd=120,
    yita=0.012,
    rho_b=1.45        # 土壤体积密度 g/cm³ (即 kg/L)

):
    """
    假设增加的土壤zn 分布在前7层土壤中
    增加的 foliar zn 只分布在第一层土壤的液相中

    两种模式  基于总含量解算； 基于现成的浓度直接加
    """
    if mode not in ("mass_balance", "direct_add"):
        raise ValueError("mode 必须是 'mass_balance' 或 'direct_add'")

    if mode == "mass_balance":  # 适用于 第一天初始化 时，需要施入 soil zn 然后通过平衡方程进行计算
        assert soil_zn_background is not None
        theta_array = np.full(101, fill_value=0.3713)

        if soil_zn != 0:
            soil_depth = 21  # 增加施加的土壤锌浓度（前 7 层）
            add_conc = soil_zn * (0.15/(soil_depth*1.45/1000))
            soil_zn_background[:7] += add_conc  # 前7个元素加

        # 质量浓度 -> 体积浓度
        v_conc_array = soil_zn_background * rho_b / 1000

        # 二次方程系数
        a = theta_array * yita
        b = theta_array + rho_b * Kd - v_conc_array * yita
        c0 = -v_conc_array
        # 判别式
        discriminant = b**2 - 4 * a * c0
        discriminant[discriminant < 0] = 0  # 避免负数导致 nan

        # 求解液相浓度（取正根）
        liquid_c = (-b + np.sqrt(discriminant)) / (2 * a)
        sorbed_c = rho_b * Kd * liquid_c / (1 + yita * liquid_c)
    elif mode == "direct_add":
        if foliar_zn != 0:
            theta_avg = (theta_array[0] + theta_array[1])/2
            add_liquid_c = foliar_zn / (3 * theta_avg)
            liquid_c[0] += add_liquid_c
            liquid_c[1] += add_liquid_c
    return sorbed_c, liquid_c


def initial_soil(day,
                 rice_type, rice_data, soil_zn, Km,  # 水稻参数
                 DisperL, DifW, Ks, yita, Alfa,  # hydrus 参数
                 croot, sprinkle_zn_today,  # 边界条件
                 hydrus_dir="hydrus",  # 上层文件夹（/day/hydrus相关文件）
                 previous_Nod_Inf_path=None,
                 soil_zn_background_arr=np.full(101, fill_value=73.33)
                 ):

    # 获得根系吸水指数
    root_uptake_index = cal_root_uptake_index(rice_data, day)

    # 获得边界条件prec, pet, lai, gwl, ctop, cbot
    boundary_con = get_boundary_con(day, rice_type, rice_data, croot=croot)

    # 建立文件夹
    new_dir = os.path.join(hydrus_dir, str(day))
    prepare_directory(new_dir)
    # 从bylw2中把文件都拷贝过去
    for root, dirs, files in os.walk("model\hydrus"):
        for file in files:
            source_file = os.path.join(root, file)
            destination_file = os.path.join(hydrus_dir, str(day), file)
            copyfile(source_file, destination_file)

    if True:
        # === 修改 LEVEL_01.DIR ===
        current_path = os.getcwd()
        target_dir = os.path.join(current_path, hydrus_dir, str(day))
        LEVEL_01_path = os.path.join(target_dir, "LEVEL_01.DIR")
        with open(LEVEL_01_path, "w") as f:
            f.write(target_dir)

        # === 修改 ATMOSPH.IN ===
        # boundary_con dict  prec, pet, lai, gwl, ctop, cbot
        ATMOSPH_IN_path = os.path.join(new_dir, "ATMOSPH.IN")
        with open(ATMOSPH_IN_path, "r+") as f:
            flist = f.readlines()
            # tAtm        Prec       rSoil       rRoot      hCritA
            # rB          hB          ht        tTop        tBot
            # Ampl        cTop        cBot   RootDepth
            # 其中需要修改的是
            flist[11] = "{:11d}{:12.5f}{:12.5f}{:12.5f}{:12d}\
    {:12d}{:12.5f}{:12d}{:12d}{:12d}\
    {:12d}{:12.5f}{:12.5g}\n".format(
                1,
                boundary_con['prec'],
                boundary_con['pet'],
                boundary_con['lai'],
                100000,
                0,
                boundary_con['gwl'],
                0,
                0,
                0,
                0,
                boundary_con['ctop'],
                boundary_con['cbot']
            )
            f.seek(0)
            f.writelines(flist)
            f.truncate()  # 确保删除可能的多余内容

        # === 修改 SELECTOR.IN ===
        # DisperL.(43), DifW(45), Ks, yita, Alfa(47), KM(60)
        # DisperL = round(SELECTOR_IN_data[0], 3)
        # DifW = round(SELECTOR_IN_data[1], 3)
        # Ks = round(SELECTOR_IN_data[2], 3)
        # yita = round(SELECTOR_IN_data[3], 3)
        # Alfa = round(SELECTOR_IN_data[4], 3)
        # Km = round(SELECTOR_IN_data[5], 3)

        SELECTOR_IN_path = os.path.join(hydrus_dir, str(day), "SELECTOR.IN")
        with open(SELECTOR_IN_path, 'r+') as f:
            flist = f.readlines()
            flist[42] = "{:11.5f}{:12.5f}{:12d}{:12d}\n".format(
                1.45,
                DisperL,
                0,
                0
            )
            flist[44] = "{:11.5f}{:12d}\n".format(
                DifW,
                0
            )
            flist[46] = "{:11.5f}{:12.5f}{:12d}{:12d}{:12d}\
    {:12d}{:12d}{:12d}{:12d}{:12d}\
    {:12d}{:12d}{:12d}{:12.5f}\n".format(
                Ks,
                yita,
                1,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                0,
                Alfa
            )
            flist[59] = "{:9d}{:10d}{:10.5f}{:10d}{:>10s}{:10d}\n".format(
                1,
                0,
                Km,
                0,
                "f",
                1
            )

            f.seek(0)
            f.writelines(flist)
            f.truncate()  # 确保删除可能的多余内容

    # 修改PROFILE.DAT

    # 从头开始模拟 通过设置土壤zn浓度背景值 土壤施锌量 foliar 施锌
    # return 相关数值

    # 1 直接把上一天的数据搬过来
    # 2 使用上一天的数据，并且更新 soilzn or foliarzn
    # 3 提供土壤锌含量背景值，并且更新 soilzn or foliarzn

    PROFILE_DAT_path = os.path.join(hydrus_dir, str(day), "PROFILE.DAT")
    if day == 1:
        # 基于土壤背景浓度值进行初始化
        sorbed_c, liquid_c = cal_soil_conc(
            foliar_zn=sprinkle_zn_today,
            soil_zn=soil_zn,
            mode="mass_balance",
            soil_zn_background=soil_zn_background_arr,
            Kd=Ks, yita=yita, rho_b=1.45
        )

        update_profile_dat(
            file_path=PROFILE_DAT_path,
            h_list=None,
            root_uptake_list=root_uptake_index,
            conc_list=liquid_c,
            sconc_list=sorbed_c
        )
    else:
        previous_Nod_Inf_path = os.path.join(
            hydrus_dir, str(day - 1), "Nod_Inf.out")
        # 从前一天的数据中获得浓度 需要更新的是 水势、根系、Conc、SConc
        nodes_out_df = read_nodinf_out(previous_Nod_Inf_path)

        theta = nodes_out_df.iloc[:, 3].to_numpy()
        h = nodes_out_df.iloc[:, 2].to_numpy()
        liquid_c = nodes_out_df.iloc[:, 11].to_numpy()
        sorbed_c = nodes_out_df.iloc[:, 12].to_numpy()

        sorbed_c, liquid_c = cal_soil_conc(
            foliar_zn=sprinkle_zn_today,
            soil_zn=soil_zn,
            mode="direct_add",

            theta_array=theta,
            liquid_c=liquid_c,
            sorbed_c=sorbed_c,

            Kd=Ks, yita=yita, rho_b=1.45
        )

        update_profile_dat(
            file_path=PROFILE_DAT_path,
            h_list=h,
            root_uptake_list=root_uptake_index,
            conc_list=liquid_c,
            sconc_list=sorbed_c
        )



def run_hydrus(filedir, day):
    current_dir = os.getcwd()
    h1ddir = os.path.join(current_dir, filedir, str(day))
    os.chdir(h1ddir)
    exe_path = os.path.join(h1ddir, "H1D_CALC.EXE")
    rc, out = subprocess.getstatusoutput(exe_path)
    os.chdir(current_dir)


def get_output(filedir, day):
    """
    return {
        "solute_uptake": solute_uptake,
        "moisture": moisture,
        "liquid_conc": liquid_conc,
        "solid_conc": solid_conc
    }

    """
    # 需要提取的结果有：每天各土壤深度的溶液、固相、总土壤浓度；每天植物对锌的吸收量
    nod_inf_path = os.path.join(filedir, str(day), "Nod_Inf.out")
    solute1_path = os.path.join(filedir, str(day), "solute1.out")
    # === 读取 Nod_Inf.out ===
    nod_inf_data = []
    with open(nod_inf_path, 'r') as f:
        for i, line in enumerate(f):
            if 123 <= i < 224:   # 文件行索引范围
                parts = line.split()
                nod_inf_data.append(parts)

    if not nod_inf_data:
        raise ValueError(f"未从 {nod_inf_path} 读取到有效数据，请检查文件行数或索引范围。")

    nodes_out_df = pd.DataFrame(nod_inf_data)

    # 提取特征列（可根据实际文件列定义）
    # 假设第2列为节点号, 第3列水分, 第11列溶液浓度, 第12列固相浓度
    moisture = nodes_out_df.iloc[:, 3].astype(float).tolist()
    liquid_conc = nodes_out_df.iloc[:, 11].astype(float).tolist()
    solid_conc = nodes_out_df.iloc[:, 12].astype(float).tolist()

    # === 读取溶质吸收文件 ===
    with open(solute1_path, 'r') as f:
        lines = f.readlines()
    if len(lines) < 2:
        raise ValueError(f"{solute1_path} 文件内容不完整")

    # 文件倒数第二行第12个字段为吸收量
    solute_uptake = float(lines[-2].split()[11])
    return {
        "solute_uptake": solute_uptake,
        "moisture": moisture,
        "liquid_conc": liquid_conc,
        "solid_conc": solid_conc
    }


def get_intial_conc(filedir):
    Nod_Inf_out = filedir + "\\" + str(1) + "\\Nod_Inf.out"
    f = open(Nod_Inf_out, 'r+')
    flist = f.readlines()
    nod_inf = []
    for j in range(13, 114):
        daduan = flist[j].split()
        nod_inf.append(daduan)
    f.close()
    nodes_out_df = pd.DataFrame(nod_inf)
    # print(nodes_out_df)
    h = nodes_out_df.iloc[:, [2]]
    Moisture = nodes_out_df.iloc[:, 3].astype(float).tolist()
    Conc = nodes_out_df.iloc[:, 11].astype(float).tolist()
    SConc = nodes_out_df.iloc[:, 12].astype(float).tolist()
    conc_array = [Conc, SConc, Moisture]
    return conc_array


def read_sumZnbot(file_dir, day):
    solute1_out = os.path.join(file_dir, str(day), "solute1.out")
    with open(solute1_out, 'r') as f:
        flist = f.readlines()
        sumZnbot = flist[-2].split()[4]
    return float(sumZnbot)



