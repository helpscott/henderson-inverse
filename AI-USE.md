# 研究分工与 AI 使用说明

**Yuchuan Shi 负责研究方向、问题提出及研究过程的组织。主要数学推导、文稿整理和验证均由 AI 完成。**

## 工作范围

- **研究与推导。** AI 参与构造候选证明、反例和辅助引理，梳理假设以及不同结论之间的依赖。正文使用“定理”“证明”等常规数学标题标识拟议结论及其论证。
- **整理。** AI 将材料编排成六篇主稿、配套证明和技术附录，整理文献对照、复核路线和复算说明。本次版本制作使用了 OpenAI Codex，包含代码整理、离线排版、书目核对及程序回放。早期工作没有随本版提供可逐次核对的完整模型版本记录。
- **验证。** AI 负责内部推演与程序复算。程序核对有限恒等式、枚举、区间估计、数值样例和预期输出。封面曲线由 [ME 中的解析模型](proofs/ME.md)计算，绘制过程见 [bind.py](tools/bind.py)，没有使用实验观测数据。

## 证据边界

本版将六篇中的新主张标为候选证明。未获得整套论证已通过独立专家评审或形式化验证的确认。重复运行相同的程序不会增加独立证明的数量。尤其需要复核长程涨落的一致估计、热力学下界所用的非退化性、无穷极限和同一固定输入上的量词。逐篇说明见[复核重点](materials/Review.md)。

署名和机构信息来自研究稿。AI 使用记录写在本文和各篇开头。机构名用于说明署名信息，不代表机构审定或认可。引用时请保留稿本版本和候选状态。对具体结论的优先权未作认定。

## Contributions and AI use

**Yuchuan Shi set the research direction, formulated the questions and organized the research process. AI performed the principal mathematical derivations, manuscript preparation and verification.**

AI was used to develop candidate proofs, counterexamples and auxiliary estimates, to organize dependencies, and to check arguments and finite calculations. OpenAI Codex was used to prepare this edition, including work on code, typesetting, literature checks and replay of the programs. A complete per-session model history for the earlier work is unavailable in this edition. The cover curve is computed from an analytical model in ME.

The proposed mathematical results await independent review. No complete formal verification or independent expert validation is claimed. Replaying a finite test does not establish the infinite-volume assertions. The affiliation identifies the researcher and implies no institutional endorsement. Please retain the version and review status in citations.
