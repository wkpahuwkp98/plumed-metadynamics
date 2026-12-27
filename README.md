# 用 PLUMED 学习元动力学

两颗 Pb 的距离缩短了，是否一定形成了共面？偏置加在神经网络输出上，怎样重新画一张以 Pb–Pb 距离和碘配位数为坐标的自由能面？

**[阅读完整讲义 · MetaD.md](MetaD.md)**

![只偏置距离时，D 往返多次而 N 很少换态](figures/hidden.png)

上图是第 6.7 节的对照。在这条模型轨迹中，只偏置距离，D 在 5.3 Å 和 5.9 Å 两侧之间穿越了 67 次，N 只换态 3 次。8 次计算得到的自由能互不相符。

## 从哪里开始

|想弄懂的问题|对应内容|
|---|---|
|相同配位数为什么可能对应不同的自由能|第一、二章，系综、投影、周期像和开关函数|
|为什么 HILLS 高度和我输入的不一样|第三、四章，普通与良温元动力学的推导|
|第一次使用 PLUMED 要检查什么|第五章，逐行读输入、输出和续算设置|
|偏置以后如何恢复概率|第六章，时变重加权、有效样本数与软墙|
|只偏置距离为什么会出错|第 6.7 节，隐藏慢变量的对照计算|
|FES 有缺口怎么处理|第七、八章，选原子对、路径连通、势垒与收敛性|

## 动手做

下面的命令从仓库根目录开始。在全新的工作目录里练习，保留自己的生产数据。`reweight.py` 和 `trace.py` 只用标准库，`well.py` 和 `hidden.py` 需要 NumPy。PLUMED 实验在 2.9 环境下测试。

```bash
cd examples

# 不需要 PLUMED
python reweight.py
python well.py
python hidden.py

# 需要 PLUMED
python trace.py
plumed driver --plumed plumed.dat --ixyz trace.xyz --length-units A --timestep 0.001 --trajectory-stride 1
python trace.py check
plumed pesmd < md.in
plumed sum_hills --hills LANDSCAPE --outfile fes.dat --mintozero
python well.py check
```

|脚本|做什么|
|---|---|
|`reweight.py`|手算并核对 90∶10 的无偏分布|
|`well.py`|在有解析答案的双阱中跑 16 次良温元动力学，看误差怎样随时间减小|
|`hidden.py`|同样的参数，分别偏置距离和碘计数，比较结果|
|`trace.py`|用规定好的坐标检查 PLUMED 的 801 帧和 16 个高斯|
|`well.py check`|检查 `pesmd` 写出的 `LANDSCAPE` 和 `cv.dat`|

例子都使用教学模型。讲义中的图由 `python figures/plot.py` 重画，绘图需要 NumPy 2.0 及以上版本和 Matplotlib 3.6 及以上版本。固定种子时，不同平台的长轨迹统计也可能略有差异。

## 相关讲义

[PLUMED 与 MetaD](MetaD.md)　[Deep-TDA](https://github.com/wkpahuwkp98/deep-tda)　[TPS](https://github.com/wkpahuwkp98/transition-path-sampling)

其他主题可参阅 [FSSH 与非绝热动力学](https://github.com/wkpahuwkp98/cp2k-nac-fssh/blob/main/FSSH.md) 和 [激子与激发态的多体理论](https://github.com/wkpahuwkp98/gw-bse-wannier-lrtddft/blob/main/exciton-tddft.md)。
