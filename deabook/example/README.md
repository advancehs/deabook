# 示例入口

**每一章的代码入口就是该章目录下的主 Notebook**（第 2—13 章）：

| 章 | 入口 | 数据集 |
|:---|:-----|:-------|
| 2 | `chap2/chap 2.ipynb` | `41Firm.csv` |
| 3 | `chap3/chap 3.ipynb` | `oecd data.xlsx` |
| 4 | `chap4/chap 4.ipynb` | `Lin-ee2015.xlsx` |
| 5 | `chap5/chap 5.ipynb` | `Lin-ee2015.xlsx` |
| 6 | `chap6/chap 6.ipynb` | `Lin-ee2015.xlsx` |
| 7 | `chap7/chap 7.ipynb` | `Lin-ee2015.xlsx` |
| 8 | `chap8/chap 8.ipynb` | `Ex4.dta`、`oecd data.xlsx` |
| 9 | `chap9/chap 9.ipynb` | `power plant data.xlsx` |
| 10 | `chap10/chap 10.ipynb` | `china data.xlsx` |
| 11 | `chap11/chap11.ipynb` | `Ex3.dta` |
| 12 | `chap12/chap12.ipynb` | `Ex4.dta` |
| 13 | `chap13/chap13.ipynb` | `Ex4.dta`、`Ex5.dta`、`province_data.dta` |

运行方式：打开该 Notebook，内核选 `demo`（默认的 `python3` 指向系统 Python，其中没有 pyomo 与 deabook），重启内核并运行所有单元即可复现本章结果；运行结果与逐格核对记录写入该章目录。第 3、4、5 章的末格会把按书稿代码生成的插图与 `manuscript/images/` 下的书稿插图按内容比对——归一到同一宽度、轻度模糊后比灰度差异像素占比，阈值 0.5%，不同 matplotlib 版本造成的画布尺寸与字形差异不计为不一致。

各章目录下不再有其他代码文件：原先的 `run_chapN.py`（从书稿代码块重建该 Notebook 的生成脚本）与 `verify_chapN.py`（末格核验与导出单元的副本）已于 2026-09-28 全部删除，原件按章备份在各自 `backups/20260928_1830_py删除前/`，删除前的 SHA-256 清单见 `backups_py_删除清单_20260928.json`。此后 Notebook 就是该章代码的唯一载体，书稿代码块若有改动，直接在 Notebook 中同步修改。

`chap14/`、`chap15/` 是第 11 章式教学代码（`dea8` 系列）的早期草稿，不属于正文任何章节，全书与代码均无引用，保留备查。
