# 校验、复算与重建

[返回首页](../README.md) · [按篇选择检查](Dependencies.md) · [验证边界](Review.md)

## 1　先核对收到的版本

下列命令都在解压后的仓库根目录运行。使用 Python 3.11 或更高版本，保留断言，勿使用 `-O`。校验和快速检验只需标准库。请先阅读将要运行的程序。

```sh
python3 -B tools/verify.py --strict
python3 -B checks/run.py smoke
```

第一条命令检查 [SHA256SUMS](../SHA256SUMS) 中的文件、21 个阅读单元的嵌入内容、编号及页码表、源文件路径和内部 Markdown 链接。`--strict` 还会提示意外文件，跳过版本控制、构建、虚拟环境、缓存及 Finder 元数据等。清单不包含自身。可另用 `shasum -a 256 -c SHA256SUMS` 交叉核对字节。校验和可发现文件变化，不能单独证明作者身份、公开时间或推理正确性。

第二条命令回放七项快速例子。它们已计入基础组的 64 项。

## 2　完整复算

参考环境为 Python 3.12.16、python-flint 0.9.0 和 NumPy 2.3.5。以下用 macOS 或 Linux 举例。Windows 可用 `.venv\Scripts\python.exe` 替代 `.venv/bin/python`。首次安装需要可用的软件包来源。

```sh
python3 -m venv .venv
.venv/bin/python -m pip install -r requirements.txt
.venv/bin/python -B tools/verify.py --strict --run all --jobs 3
```

| 选项 | 对象 | 参考记录 |
|---|---|---|
| `--run base` | [基础组](../checks/README.md)的 55 个标准库例子与 9 个扩展例子 | [各程序输出](../checks/expected/)及 [grid.csv](../checks/R/grid.csv) |
| `--run new` | [8 项专项](../verification/README.md) | [同名日志](../verification/) |
| `--run all` | 两组，合计 72 项 | 上述全部记录 |

安装好依赖后可离线运行。`--jobs` 仅控制基础组的并发数，资源不足时可设为 1。每项使用新进程，比较返回状态与标准输出。统一换行符和文末空行，导出 CSV 逐字节比较。运行器不会改写参考答案。若有差异，请先保留首个差异、环境和命令。

只想检查某个估计时可运行

```sh
.venv/bin/python -B checks/run.py --only verify_shape shape_arb
.venv/bin/python -B verification/check_matching.py
```

## 3　阅读器和 PDF 检查

阅读已有版本只需打开 [PDF](../Henderson-six.pdf) 或 [离线阅读器](../index.html)。下列操作用于检查和重建排版。复算不依赖这些工具。建议在单独副本内操作，重建会覆盖 PDF 和定位数据。

参考构建使用 Node.js 24.24.0、Playwright 1.62.1、Google Chrome，Python 库见 [tools/requirements.txt](../tools/requirements.txt)。安装后可先检查现有 PDF 和阅读器。

```sh
.venv/bin/python -m pip install -r tools/requirements.txt
npm install --ignore-scripts --no-package-lock
.venv/bin/python -B tools/check_pdf.py
node tools/test-reader.cjs
```

在 macOS 上工具优先使用标准位置的 Chrome。也可设置 `CHROME_PATH` 指向已安装的 Chrome 或 Chromium 可执行文件。没有适用浏览器时可先运行 `npx playwright install chromium`。离线阅读器的脚本、样式与公式字体随包附带。测试程序拒绝外部网络请求。

## 4　从源文生成合订本

正文应有可用的中文字体。封面与索引默认使用 macOS 的黑体及宋体。其他环境请将 `CN_REGULAR`、`CN_BOLD`、`CN_TITLE` 分别设为可嵌入中文 TrueType 字体的文件路径。使用 TTC 可分别设置同名变量追加 `_INDEX` 指定字库编号，手动指定路径时默认 0。使用者需确认对所选字体的使用权限。

```sh
.venv/bin/python -B tools/index.py
node tools/print.cjs
.venv/bin/python -B tools/bind.py
.venv/bin/python -B tools/citations.py
.venv/bin/python -B tools/check_pdf.py --compare
node tools/test-reader.cjs
```

`index.py` 从 Markdown 提取段落、标题、定理与式号。`print.cjs` 生成各单元的临时页面和位置记录。`bind.py` 绘制封面曲线、组装目录、链接与书签，并同步页码。`--compare` 按同一分辨率比较合订前后各单元的渲染。阅读器测试遍历全部单元，核对检索、导航、公式解析、标签位置及三种窗口宽度。

字体、浏览器及生成器元数据均会影响字节，分页也可能变化。更换排版环境后请重新检查目录与位置记录。发布清单针对收到的版本，重建后无需期待原 PDF 的校验和仍然匹配。以上程序没有检查数学定理是否成立。

## 5　分印本、引文与摘要

`tools/citations.py` 读取合订本、各篇源文、页码表和 [分篇说明](../tools/parts.json)。它按原页码复制正文，保留篇内公式跳转。跨篇引用跳转到新增的配套证明索引。配套证明全文以合订本为准。脚本同时写出 [六条 BibTeX 引文](../citations/parts.bib)和[独立摘要页](../citations/index.html)，后一文件解压后可在本地打开。静态样式位于 `citations/style.css`。

生成器默认离线运行，分篇 BibTeX 的网址指向 GitHub 上 v1.0.0 对应的分印本。若摘要页以后有真实公开地址，可在单独工作副本中向 `tools/citations.py` 传入 `--base-url` 和 `--publication-date`。前者为实际呈现这些 HTML 页面及 PDF 的 HTTPS 目录，后者为真实公开日期，格式为 YYYY-MM-DD。该步骤仅生成本地文件，不连接网站。公开链接、版本和校验值需与实际发布的内容相符。公开或提供元数据都不保证被学术搜索引擎收录。
