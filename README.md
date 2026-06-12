# Zinc-enriched-rice-minimal

本项目用于运行水稻锌吸收与土壤运移耦合模拟，主入口为 `main.py`。  
当前版本已按“最小可运行”整理，保留了运行 `main.py` 所需的核心代码与输入数据。

## 1. 运行环境

- 建议系统：Windows
- Python 环境：`conda` 的 `wofost` 虚拟环境
- 关键依赖（已在 `wofost` 环境中使用）：
  - `numpy`
  - `pandas`
  - `tqdm`
  - `sympy`
  - `scipy`
  - `matplotlib`

## 2. 项目结构（与运行相关）

- `main.py`：主程序入口，组织整套模拟流程
- `wofost.py`：调用 PCSE/WOFOST，生成逐日作物数据
- `utils/utils.py`：HYDRUS 输入构建、执行与结果读取
- `model/`：
  - `znuptrantwo.py`：作物锌吸收与分配过程
  - `calricezn.py`：精米/颖壳锌浓度计算
  - `mycalet0.py`：辅助计算模块
  - `hydrus/`：HYDRUS 模板与执行文件来源目录
- `crop_input/`：
  - `pcse/`：WOFOST 所需 `*.agro`、`ec3.soil`、气象文件等
  - `WOFOST_crop_parameters-master/`：作物参数 YAML
- `field_obs/boundary_condition.csv`：边界条件输入
- `pcse/`：项目内置的 PCSE 代码

## 3. 运行方法

在项目根目录执行：

```bash
conda activate wofost
python main.py
```

或直接指定解释器：

```bash
C:/Users/91373/anaconda3/envs/wofost/python.exe main.py
```

## 4. 输出结果

默认输出到 `results/Field_exp_simulations/`，主要包括：

- `Field_2/field2_cropdata.csv`
- `Field_2/field2_soildata.csv`
- `Field_2/field2_solute_uptake_data.csv`
- `Field_2/field2_zn_data.csv`
- `Field_2/field2_zn_content_data.csv`
- `Field_2/field2_sumZnbotdata.csv`
- `extract_data.csv`

## 5. 已补充的实验模型代码


- 十年连续情景模拟土壤锌浓度比较：
  - 入口：`scripts/run_ten_years.py`
- 不同施锌情景下精米锌浓度比较：
  - 情景模拟入口：`scripts/simqingjing20251105.py`

建议使用 `wofost` 环境运行：

```bash
C:/Users/91373/anaconda3/envs/wofost/python.exe scripts/run_ten_years.py
C:/Users/91373/anaconda3/envs/wofost/python.exe scripts/simqingjing20251105.py
```

## 6. 常见问题

1. `FileNotFoundError: ... crop_input ...`  
   请确认在项目根目录运行，且 `crop_input/` 存在。

2. `No module named 'wofost'`  
   请使用 `wofost` 环境运行，不要用 `base` 环境。

3. `boundary_condition.csv` 缺失  
   请确认 `field_obs/boundary_condition.csv` 存在。

