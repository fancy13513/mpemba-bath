# 玻色热浴中强姆潘巴效应的谱指数界限与最小能级数

**第二版研究稿 · 2026 年 12 月 29 日 · 未投稿，未经独立同行评议**

[Reading PDF (printed from HTML)](manuscript.pdf) · [Read the paper (Markdown)](manuscript.md) · [REVTeX 4.2](manuscript.tex) · [Offline HTML](manuscript.html) · [Reproduction guide](SUPPLEMENT.md)

**Research draft V2.** This work involved substantial AI assistance, including proofs, writing and computational checks. It has not undergone independent human verification or peer review. Priority has not been established. See the AI Use Disclosure in the manuscript.

本稿研究实现强姆潘巴效应所需的最少能级数。这里要在给定非浴初温消去最慢布居模式，只能改变能谱。假设正有限热浴温度、各能级互异、全连接、所有能级对的耦合强度相同，向下速率为

$$
D(d)=d^{s-1}e^{-cd}/(1-e^{-d}),\qquad d>0 .
$$

| 条件 | 最少能级数 |
|---|---|
| $s\leq2$ | 任意有限维均不可能 |
| $s>2$，除下列情形 | 3 |
| $s=4$ 且 $c=0$，即无截止三次幂 | 4 |

![无截止三次幂模型的两组算例](four.svg)

上图纵轴已消去热浴温度处必然存在的零点。橙色实线为四能级，蓝色虚线为去掉最高能级后剩余的三能级。零点对应额外的强效应温度。解析下界涵盖所有三能级谱。该下界不适用于普通的曲线交叉。

## 文件与复现

在 GitHub 上可直接阅读 [英文 Markdown](manuscript.md)。要离线阅读，请下载仓库 ZIP，解压后用浏览器打开 **manuscript.html**。公式用 MathML，两张 SVG 已嵌入。源码和网页均不调用外部渲染服务。正式排版以 **manuscript.tex** 为准。[PDF 阅读版](manuscript.pdf) 由离线 HTML 打印生成，已检查 16 页版面。REVTeX 源码的离线编译未完成。

解压后在本目录运行。使用 Python 标准库，实际验证环境为 Windows 上的 Python 3.14.7。脚本输出到标准输出，不安装依赖，也不更改文件。

~~~sh
python -I -S -B independent.py
python -I -S -B stress.py
python -I -S -B -X utf8 four.py
python -I -S -B four.py --csv
python -I -S -B -X utf8 relaxation.py
python -I -S -B relaxation.py --csv
python -I -S -B -X utf8 reader.py
~~~

- **independent.py** 从平衡边流、行列式和伴随矩阵计算。与 **independent.txt** 对照。六个非浴根区间、导数符号、两组永久反转均有有理数证书。
- **stress.py** 检验不等式、极端能隙、截止与四能级摄动，参见 **stress.txt**。属于抽查，不能代替解析证明。
- **spectrum.py** 提供浮点对角化。**four.py** 生成图 1 和 **four.csv**，**relaxation.py** 生成图 2 和 **curves.csv**。
- **reader.py** 只用来把本稿转换成离线阅读版。它只支持稿中出现的公式语法。

所有图均由速率方程计算。未使用实验数据。AI 深度参与了证明、写作和计算复核，详见正文披露。尚无独立人工核验，未经同行评议，未证实研究优先权。未填写作者、单位、利益冲突、资金来源或代替研究者作出声明。
