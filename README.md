# Henderson 逆问题 · 存在性、信息与定量反演

*The Inverse Henderson Problem — Existence, Information and Quantitative Inversion*  
**Yuchuan Shi　香港科技大学（广州）**  
学术联系　<yshi647@connect.hkust-gz.edu.cn>  
六篇研究手稿 · v1.0.0 · 稿本日期 2026 年 12 月 19 日 · [English overview](README.en.md)

[下载 v1.0.0 完整包](https://github.com/helpscott/henderson-inverse/releases/download/v1.0.0/Henderson-GitHub-v1.0.0.zip) · [阅读合订本](Henderson-six.pdf) · [六篇 BibTeX](citations/parts.bib) · [三页导读](materials/Guide.md) · [复核重点](materials/Review.md) · [按篇查证明与程序](materials/Dependencies.md) · [复算方法](materials/BUILD.md)

> **研究分工与状态**  
> Yuchuan Shi 负责研究方向、问题提出及研究过程的组织。主要数学推导、文稿整理和验证均由 AI 完成。六篇均为候选证明，尚待独立复核。程序复算只能核对指定的有限计算。详见 [AI 使用说明](AI-USE.md)。

给定温度、密度和二体关联函数，能否找到一个成对势，使某个平衡态精确重现这些统计？若确有解，只能逐步查看有限距离内的数据时，怎样逼近整个势？观测带有误差时，哪些量还可以稳定恢复？

本集讨论连续空间的平稳单组分模型。第一篇从 [Frommer、Hanke 与 Jansen 在 2019 年提出的指定化学势问题](https://www.numerik.mathematik.uni-mainz.de/files/2019/11/henderson_final.pdf#page=7)出发。第二至四篇区分不同的读数方式，第五和第六篇给出范数、误差和迭代条件。

## 六篇主稿

合订本共 170 页。第 7–58 页为六篇正文。九份配套证明和三份技术附录在第 59–166 页。最后四页列出复核重点与相关文献。分印本保留原页码，篇末另附英文概述、证明位置和引用示例。完整证明请连同合订本查阅。

| 篇次及源文 | 本篇的候选结论与适用条件 | 分印本及引文 |
|---|---|---|
| [Ⅰ　一般存在性与最大熵](papers/01.md) | 在规定势类中给出存在性判据。一个硬杆例中，熵最优过程唯一，仍无允许的成对势能实现给定统计。 | [PDF 7–12](citations/01.pdf) · [BibTeX](citations/01.bib) |
| [Ⅱ　构造性反演与极限层数](papers/02.md) | 分箱输入下，有解时两层有序极限足够，一维上不能减为一层。未承诺有解时，判定兼恢复需要三层。 | [PDF 13–23](citations/02.pdf) · [BibTeX](citations/02.bib) |
| [Ⅲ　局部观测的反演下界](papers/03.md) | 一维单位硬核、核外连续势、场未知时，即使可精读任意有限窗口，也可能无法用一列近似恢复全局势。 | [PDF 24–28](citations/03.pdf) · [BibTeX](citations/03.bib) |
| [Ⅳ　热力学读数与全局恢复](papers/04.md) | 在有解和局部函数读数下，给定最终可靠并收敛的负比相对熵下界，可以整列恢复。一般线性读数的分类另需附录 H。 | [PDF 29–36](citations/04.pdf) · [BibTeX](citations/04.bib) |
| [Ⅴ　稳定性与最优误差](papers/05.md) | 比较加权误差与全局绝对积分误差。在附加矩界的低密度类中考察固定窗口的最优误差阶。 | [PDF 37–48](citations/05.pdf) · [BibTeX](citations/05.bib) |
| [Ⅵ　低密度反演与 IBI](papers/06.md) | 密度充分低、有共同势类界且每步重调活度时，从平均力势出发的精确迭代玻尔兹曼反演几何收敛。 | [PDF 49–58](citations/06.pdf) · [BibTeX](citations/06.bib) |

**读法。** 先看[导读](materials/Guide.md)中的三种数据模型。若关心最大熵与可实现性的差别，可直接读[硬杆反例 ME](proofs/ME.md)。若关心为什么单列方法会失败，先读[第三篇](papers/03.md)构造同一固定输入的步骤，再查长程估计。第二篇的层数下界另有证明。第五篇第 9 节与 [Frommer 和 Hanke 的谱分析预印本](https://arxiv.org/abs/2612.28304)对照两种不同的扰动及误差范数。

**定位。** 下载并解压后，用浏览器打开[分篇摘要与引用页](citations/index.html)或[离线阅读器](index.html)。阅读器的公式和检索数据均在本地。按 `/` 搜索，可试 `定理 Z1`、`式 H3`、`引理 H3`、`V.12`。工具栏给出对应的源文和合订本页码。在 GitHub 网页上可直接阅读 Markdown，精确排版请看 PDF 或本地阅读器。

## 复算与复核

Python 3.11 及以上可先核对[文件清单](SHA256SUMS)和索引，再用标准库运行七项快速检验。

```sh
python3 -B tools/verify.py --strict
python3 -B checks/run.py smoke
```

[64 项基础程序](checks/README.md)与[8 项专项检验](verification/README.md)均附参考输出。全部复算和 PDF 重建方法见[环境与命令](materials/BUILD.md)。完整复核还需检查无限体积极限、算子估计及量词次序。第三篇的长程论证、第四篇的热力学下界与附录 H4 的范围见[复核说明](materials/Review.md)。

欢迎报告具体问题。请注明版本、篇次、定理或式号、首处疑点及所用假设。如为计算差异，请附命令、依赖版本和首处输出差异。

## 引用与使用

引用某一项结果时，请选用表中该篇的 BibTeX，并注明篇次、候选状态及定理或式号。比如讨论最大熵的反例时，可引用[第一篇](citations/01.pdf)的定理 I.3。涉及多篇间的关系时，可用[整集引文](CITATION.bib)。

建议引用为「Yuchuan Shi，*Henderson 逆问题 · 存在性、信息与定量反演*，六篇研究手稿，v1.0.0，2026，候选证明待独立复核」，并附具体篇次与编号。稿本日期用于区分版本。

[引用信息](CITATION.cff) · [BibTeX](CITATION.bib) · [文献对照](materials/References.md) · [权利说明](RIGHTS.md) · [第三方组件](THIRD_PARTY.md)
