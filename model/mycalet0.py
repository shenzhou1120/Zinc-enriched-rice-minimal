'''
copyright@liushenzhou
email:2016301580163@whu.edu.cn
'''

import os
import re
import math
import numpy as np
import pandas as pd


class RefPET():
    def __init__(self, year, month, day, latitude, elevation, Tmax, Tmin, RHmax=None, RHmin=None, RHmean=None,
                 u2 = None,u10=None, n=None,Ra=None,Rs = None,
                 Ta=None, Tb=None, latitude_mode=None,cloudiness = None,early_growth_stage =  None,fast_growth_stage =  None,
                middle_growth_stage =  None,last_growth_stage =  None, Kcini= None, Kcmid= None, Kclast= None, plant_date =  None):
        """
        基于Penman-Monteith公式计算潜在蒸散发PET
        year, month, day, latitude, elevation, Tmax, Tmin, RHmax=None, RHmin=None, RHmean=None, u10=None,
                 n=None,Ra=None,Rs = None,
                 Ta=None, Tb=None, latitude_mode=None,cloudiness = None,early_growth_stage =  None,fast_growth_stage =  None,
                middle_growth_stage =  None,last_growth_stage =  None, Kcini= None, Kcmid= None, Kclast= None, plant_date =  None
        """
        self.year = int(year)
        self.month = int(month)
        self.day = int(day)
        self.z = elevation
        self.latitude = latitude
        self.latitude_mode = latitude_mode  # mode =1,23.56;mode=2,23,45
        self.Tmax = Tmax
        self.Tmin = Tmin
        self.RHmax = RHmax
        self.RHmin = RHmin
        self.RHmean = RHmean
        self.n = n
        self.u10 = u10
        self.u2 = u2
        self.Ta = Ta
        self.Tb = Tb
        self.cloudiness = cloudiness # 云量
        self.early_growth_stage = early_growth_stage # 生长初期的天数
        self.fast_growth_stage = fast_growth_stage # 快速生长期的天数
        self.middle_growth_stage = middle_growth_stage # 生长中期的天数
        self.last_growth_stage = last_growth_stage # 生长末期的天数
        self.Kcini = Kcini # 生长初期的作物系数
        self.Kcmid = Kcmid # 生长中期的作物系数
        self.Kclast = Kclast
        self.plant_date = plant_date # 播种日期的日序数
        self.Rs = Rs  # 太阳总辐射


        """
        系数库
        a_s: 太阳辐射截距
        b_s: 太阳辐射系数
        gsc: 太阳常数
        alpha: 参考作物反照率(一般选用绿色草地0.23)
        sigma: 斯蒂芬·玻尔兹曼常数(MK·K^-4·m^-2·d^-1)
        """
        self.a_s = 0.25
        self.b_s = 0.50
        self.gsc = 0.0820
        self.alpha = 0.23
        self.sigma = 4.903e-9

        """
        中间变量
        """
        self.Tmean = (self.Tmin + self.Tmax) / 2  # Tmean:平均温度
        self.P = None  # P: 气压(kPa)
        self.alphaP = None  # alphaP: Δ, 饱和水汽压曲线斜率(kPa/℃)
        self.Rn = None  # Rn: 地表净辐射(MJ/(m·d))
        self.G = None  # G: 土壤热通量(MJ/(m^2·d))
        self.gama = None  # gama: γ, 干湿表常数(kPa/℃)
        self.u2 = self.u2  # u2: 2米高处风速(m/s)
        self.es = None  # es: 饱和水汽压(kPa)
        self.ea = None  # ea: 实际水汽压(kPa)
        self.j = self.calculate_j()  # j：日序数
        self.phi = self.calculate_phi()  # Ψ：地理纬度
        self.Rns = None  # Rns：短波辐射
        self.Rnl = None  # 长波辐射
        
        self.Ra = None  # 大气边缘辐射
        self.N = None  # 潜在最大日照时数
        self.dr = None  # 日地相对距离的倒数
        self.Ws = None  # 日照时数角
        self.delta = None  # δ日倾角
        self.Uh = None  # 给定的高程的风速
        self.h = None  # 风速测量点的高程
        self.e0T = None  # 空气温度T时的水汽压
        self.Rso = None
        self.check = 1

        """单站点 日潜在蒸散发 PET"""
        self.PET = None

    # 检查值得范围
    def check_value(self):
        if self.latitude < 0.0 or self.latitude > 90.0:
            self.check = 0
        elif self.z < -100.0 or self.z > 10000.0:
            self.check = 0
        elif self.Tmin < -100.0 or self.Tmin > 60.0:
            self.check = 0
        elif self.Tmax < -100.0 or self.Tmax > 60.0:
            self.check = 0
        elif self.RHmean < 0.0 or self.RHmean > 100.0:
            self.check = 0
        # elif self.u10 < 0 or self.u10 > 100:
        #     self.check = 0
        # elif self.n < 0 or self.n > 24:
        #     self.check = 0
        return self.check

    #  设置系数库
    def set_as(self, a_s):
        self.a_s = a_s

    def set_bs(self, b_s):
        self.b_s = b_s

    def set_gsc(self, gsc):
        self.gsc = gsc

    def set_alpha(self, alpha):
        self.alpha = alpha

    def set_sigma(self, sigma):
        self.sigma = sigma

    def calculate_PET(self):
        """计算潜在蒸散发PET(mm/d)"""

        self.PET = (0.408 * self.alphaP * (self.Rn - self.G) + self.gama * 900 / (self.Tmean + 273) * self.u2 * (
                self.es - self.ea)) / (self.alphaP + self.gama * (1 + 0.34 * self.u2))
        return self.PET

    def calculate_alphaP(self):
        """饱和水汽压曲线斜率alphaP (kPa/℃)"""
        self.alphaP = 4098 * (0.6108 * np.exp(17.27 * self.Tmean / (self.Tmean + 237.3))) / (self.Tmean + 237.3) ** 2
        return self.alphaP

    def fe(self, T):
        # 使用e0Twet（湿球温度下的饱和水汽压）近似代替ea
        e = 0.6108 * np.exp(17.27 * T / (T + 237.3))
        return e

    def calculate_es(self):

        """计算饱和水汽压es (kPa)"""
        self.es = (self.fe(self.Tmax) + self.fe(self.Tmin)) / 2
        return self.es

    def calculate_ea(self):

        def calwith_RHmaxRHmin(Tmax, Tmin, RHmax, RHmin):
            ea = (self.fe(Tmin) * RHmax / 100 + self.fe(Tmax) * RHmin / 100) / 2
            return ea

        def calwith_RHmax(Tmin, RHmax):
            ea = self.fe(Tmin) * RHmax / 100
            return ea

        def calwith_RHmean(Tmax, Tmin, RHmean):
            ea = RHmean / 100 * ((self.fe(Tmax) + self.fe(Tmin)) / 2)
            return ea

        """计算实际水汽压ea (kPa)"""
        if self.Tmax is not None and self.Tmin is not None and self.RHmax is not None and self.RHmin is not None:
            self.ea = calwith_RHmaxRHmin(self.Tmax, self.Tmin, self.RHmax, self.RHmin)
        elif self.Tmin is not None and self.RHmax is not None:
            self.ea = calwith_RHmax(self.Tmin, self.RHmax)
        elif self.Tmax is not None and self.Tmin is not None and self.RHmean is not None:
            self.ea = calwith_RHmean(self.Tmax, self.Tmin, self.RHmean)
        else:
            print("you can't calculate ea!")
        return self.ea

    def calculate_G(self):
        """计算土壤热通量G"""
        # 先假设G=0
        self.G = 0
        return self.G

    def calculate_j(self):
        """
        计算日序，即第1到365或366天，1月1日取日序为1
        :param year: 年份
        :param month: 月份
        :param day: 日
        :return:
        """

        def isleapyear(year):
            """判断是否为闰年"""
            if (year % 100 != 0) & (year % 4 == 0):
                return True
            elif year % 400 == 0:
                return True
            else:
                return False

        def day_num_in_month(year, month):
            """返回每月天数"""
            if month == 2:
                if isleapyear(year):
                    return 29
                else:
                    return 28
            elif (month == 1) or (month == 3) or (month == 5) or (month == 7) or (month == 8) or (
                    month == 10) or (month == 12):
                return 31
            elif (month == 4) or (month == 6) or (month == 9) or (month == 11):
                return 30

        self.j = 0
        if self.month != 1:
            for i in range(1, self.month):
                self.j += day_num_in_month(self.year, i)
        self.j += self.day
        return self.j

    def calculate_phi(self):
        # 先只计算弧度制的
        self.phi = self.latitude * np.pi / 180
        return self.phi

    def calculate_Ra(self):
        self.calculate_dr()
        self.calculate_Ws()
        self.calculate_phi()
        self.calculate_delta()
        self.Ra = 24 * 60 / np.pi * self.gsc * self.dr * (
                self.Ws * np.sin(self.phi) * np.sin(self.delta) + np.cos(self.phi) * np.cos(self.delta) * np.sin(
            self.Ws))
        return self.Ra

    def calculate_dr(self):
        """计算日地平均距离dr"""
        if self.j is None:
            self.calculate_j()
        self.dr = 1 + 0.033 * np.cos(2 * np.pi / 365 * self.j)
        return self.dr

    def calculate_delta(self):
        """计算太阳磁偏角delta"""
        if self.j is None:
            self.calculate_j()

        self.delta = 0.4093 * np.sin(2 * np.pi / 365 * self.j - 1.39)
        return self.delta

    def calculate_Ws(self):
        """计算日出时角ws"""
        if self.phi is None:
            self.calculate_phi()
        if self.delta is None:
            self.calculate_delta()
        self.Ws = np.arccos(-np.tan(self.phi) * np.tan(self.delta))
        return self.Ws

    def calculate_n(self):

        if self.n is None and self.cloudiness is not None:
            self.calculate_N()
            self.n = (100-self.cloudiness)/100*self.N
        return self.n

    def calculate_N(self):

        """计算最大可能日照时数N"""
        if self.Ws is None:
            self.Ws = self.calculate_Ws()
        self.N = 24 / np.pi * self.Ws
        return self.N

    def calculate_Rs(self):
        """计算太阳辐射Rs"""
        if self.Rs is not None:
            return self.Rs
        if self.N is None:
            self.calculate_N()
        if self.Ra is None:
            self.calculate_Ra()
        self.Rs = (self.a_s + self.b_s * self.n / self.N) * self.Ra
        return self.Rs

    def calculate_Rns(self):

        """计算短波辐射Rns"""
        self.calculate_Rs()
        self.Rns = (1 - self.alpha) * self.Rs
        return self.Rns

    def calculate_Rso(self):
        """计算Rso"""
        self.calculate_Ra()
        self.Rso = (0.75 + 2e-5 * self.z) * self.Ra
        return self.Rso

    def calculate_Rnl(self):
        """计算支出的净长波辐射Rnl"""
        if self.ea is None:
            self.calculate_ea()
        if self.Rs is None:
            self.calculate_Rs()
        if self.Rso is None:
            self.calculate_Rso()
        self.Rnl = self.sigma * ((self.Tmax + 273.16) ** 4 + (self.Tmin + 273.16) ** 4) / 2 * (
                0.34 - 0.14 * (self.ea ** 0.5)) * (1.35 * self.Rs / self.Rso - 0.35)
        return self.Rnl

    def calculate_Rn(self):

        """计算净辐射Rn"""
        self.calculate_Rns()
        self.calculate_Rnl()
        self.Rn = self.Rns - self.Rnl
        if self.Rn < 0:
            print(self.Rn)
        return self.Rn

    def calculate_gama(self):
        """计算平均气压"""
        if self.P is None:
            self.P = 101.3 * ((293 - 0.0065 * self.z) / 293) ** 5.26
        """计算干湿表常数γ"""
        self.gama = 0.665e-3 * self.P
        return self.gama

    def calculate_u2(self):
        """计算2米处风速(m/s)"""
        if self.u2 is not None:
            return self.u2
        else:
            self.u2 = self.u10 * 4.87 / np.log(67.8 * 10 - 5.42)
            return self.u2

    def refPET_main(self):
        """计算中间变量"""
        self.check_value()
        if self.check ==0:
            self.PET = 0
        else:
            self.calculate_n()
            self.calculate_N()
            self.calculate_alphaP()
            self.calculate_G()
            self.calculate_es()
            self.calculate_ea()
            self.calculate_Rn()
            self.calculate_u2()
            self.calculate_gama()

            """计算潜在蒸散发"""
            self.calculate_PET()
        return self.PET

    def Hargreaves_ET0(self):
        # 使用Hargreaves ET0方程来评价ET0值。在此式中，ET0和Ra的单位均为mm/day。
        # 此法算出的ET0需要使用临近气象站的Penman公式法和Hargreaves ET0方程算的ET0进行线性回归修正的系数进行修正。
        # 此方法在风速很大时（>3m/s）有预报值低于实际值的趋势，而在相对湿度很高的情况下有预报值高于实际值的趋势。
        self.calculate_Ra()
        evaporation = 0.408*self.Ra
        self.PET = 0.0023 * (self.Tmean + 17.8) * ((self.Tmax - self.Tmin) ** 0.5) * evaporation
        return self.PET

    def judge_grow_stage(self, i):
        early_stage = self.early_growth_stage
        fast_stage = early_stage + self.fast_growth_stage
        middle_stage = fast_stage + self.middle_growth_stage
        last_stage = middle_stage + self.last_growth_stage
        if i > last_stage:
            stage = 0
        elif i > middle_stage and i <= last_stage:
            stage = 4
        elif i > fast_stage and i <= middle_stage:
            stage = 3
        elif i > early_stage and i <= fast_stage:
            stage = 2
        elif i <= early_stage and i > 0:
            stage = 1
        else:
            stage = 0
        return stage

    def Single_crop_coefficient_method(self):
        i = self.j - self.plant_date
        stage = self.judge_grow_stage(i)
        if i>=0 and i <= self.early_growth_stage+self.fast_growth_stage+self.middle_growth_stage+self.last_growth_stage:
            if stage == 1:
                Kc = self.Kcini
            elif stage == 2:
                Kc = self.Kcini + ((i - self.early_growth_stage) /self.fast_growth_stage) * (self.Kcmid - self.Kcini)
            elif stage == 3:
                Kc = self.Kcmid
            elif stage == 4:
                Kc = self.Kcmid + ((i - self.early_growth_stage - self.fast_growth_stage - self.middle_growth_stage) / self.last_growth_stage) * (self.Kclast - self.Kcmid)
            else:
                Kc =0
        else:
            Kc = 0
        return Kc
