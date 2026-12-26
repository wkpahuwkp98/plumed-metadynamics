# 用 PLUMED 学习元动力学

两颗 Pb 的距离缩短了，是否一定形成了共面？偏置加在神经网络输出上，怎样重新画一张以 Pb–Pb 距离和碘配位数为坐标的自由能面？

**[阅读完整讲义 · MetaD.md](MetaD.md)**

![双阱自由能在良温偏置下的变化](figures/well.png)

## 从哪里开始

|想弄懂的问题|对应内容|
|---|---|
|相同配位数为什么可能对应不同的自由能|第一、二章，系综、投影、周期像和开关函数|
|为什么 HILLS 高度和我输入的不一样|第三、四章，普通与良温元动力学的推导|
|第一次使用 PLUMED 要检查什么|第五章，逐行读输入、输出和续算设置|
|偏置以后如何恢复概率|第六章，时变重加权、有效样本数与软墙|
|FES 有缺口怎么处理|第七、八章，选原子对、路径连通、势垒与收敛性|

## 动手做

下面的命令从仓库根目录开始。在全新的工作目录里练习，保留自己的生产数据。Python 小程序只用标准库。PLUMED 实验在 2.9 环境下测试。

```bash
cd examples
python reweight.py
python trace.py
plumed driver --plumed plumed.dat --ixyz trace.xyz --length-units A --timestep 0.001 --trajectory-stride 1
python trace.py check
plumed pesmd < md.in
plumed sum_hills --hills LANDSCAPE --outfile fes.dat --mintozero
```

第一个练习手算并核对 90∶10 的无偏分布。第二个用规定好的坐标检查 801 帧和 16 个高斯。最后一个让偏置真正参与动力学，在有解析答案的二维双阱中检查误差。三个例子都使用教学数据。

## 相关讲义

[PLUMED 与 MetaD](MetaD.md)　[Deep-TDA](https://github.com/wkpahuwkp98/deep-tda)　[TPS](https://github.com/wkpahuwkp98/transition-path-sampling)

其他主题可参阅 [FSSH 与非绝热动力学](https://github.com/wkpahuwkp98/cp2k-nac-fssh/blob/main/FSSH.md) 和 [激子与激发态的多体理论](https://github.com/wkpahuwkp98/gw-bse-wannier-lrtddft/blob/main/exciton-tddft.md)。
