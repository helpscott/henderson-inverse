# 第三方材料 · Third-party materials

## 离线阅读器

[KaTeX 0.16.22](https://github.com/KaTeX/KaTeX/tree/v0.16.22) 的浏览器脚本、样式及 WOFF2 字体位于 [tools/katex](tools/katex/)。随包保留项目的 [MIT 许可及版权声明](tools/katex/LICENSE.txt)。样式表使用本地字体文件。本地阅读无须连接服务器。手动打开对外文献链接时，浏览器会访问相应网站。

## 构建、程序与文献

复算依赖 python-flint、NumPy。合订本由 Playwright、Chromium 内核浏览器、ReportLab 与 pypdf 配合生成，并用 pypdfium2 检查。版本见[复算依赖](checks/requirements.txt)、[排版依赖](tools/requirements.txt)和 [Node 依赖](package.json)。仓库未附这些运行环境、系统字体安装包或第三方论文全文。学术来源见[文献对照](materials/References.md)及各篇引用。

## English

The offline reader includes KaTeX 0.16.22, its styles and accompanying WOFF2 fonts. The [original licence and notice](tools/katex/LICENSE.txt) are included. The computational and typesetting environments are installed separately. The PDF uses embedded font subsets. Third-party articles are referenced by citation and link. Their respective terms continue to apply.
