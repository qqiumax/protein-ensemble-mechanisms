# protein-ensemble-mechanisms — 交付/投稿包（S9）

目标期刊/交付对象：待填
投稿系统 / 截止：待填

## 1. 目标与格式

- [ ] 3 个候选（scope 契合、同类文章、周期、APC、预印本政策）；官方 guidelines 存到 `journal-requirements/`
- [ ] 字数 / 图数 / 参考文献格式逐条对齐
- [ ] 图：线图 ≥600 dpi，位图 ≥300 dpi；字号与栏宽符合要求
- [ ] 表：三线表、单位、n、统计符号

## 2. 正文与引用

- [ ] 标题页：题目、作者、单位、通讯、ORCID
- [ ] 摘要达标；关键词 3–6 个
- [ ] `rcp refs` 无缺失引用；`rcp refs --emit` 的 DOI 全部过 `reference_verify`
- [ ] 正文数字与 `05-analysis/results/` 一致（`rcp check --stage S7`）

## 3. 声明类

- [ ] Cover letter（一页：问题、贡献、为何适合）
- [ ] Data availability（仓库与访问号/DOI）
- [ ] Code availability（脚本、版本、运行方式）
- [ ] AI 使用声明（按刊物口径）
- [ ] Author contributions（CRediT）
- [ ] Competing interests / Funding
- [ ] Ethics（涉及人/动物时；纯计算写 Not applicable）
- [ ] 委托/外包说明（机构 + 方法标准 + 报告编号）

## 4. 补充材料

- [ ] Supplementary 与正文编号一致
- [ ] 图源文件 + 生成脚本 + 数据/代码仓库链接
- [ ] 打包自检：`rcp check --strict`
