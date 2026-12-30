# molspec-mcp（中文说明）

![python](https://img.shields.io/badge/python-3.11%2B-blue)
![license](https://img.shields.io/badge/license-MIT-green)
![mcp](https://img.shields.io/badge/MCP-stdio%20server-purple)
![tools](https://img.shields.io/badge/tools-21-orange)

**把科研人员的创意、假说与机制构想，转化为高精度、可复现、不出错的 PyMOL 论文级图件与结构模型。**

> [English](README.md) | **简体中文**

---

## 为什么叫 `MolSpec`？

**MolSpec = Molecular Specification（分子规范书 / 分子精密蓝图）**。  
就像建筑施工前必须先有严丝合缝的工程图纸与规格书一样，在论文图或答辩图正式产出之前，`MolSpec` 负责把分子的几何坐标、键级、芳环法向、盐桥、空间位阻与像素级 QA 全部**按规范算准、核实，并固化成 `scene_manifest.json`**。姊妹包 **[NanoStage](https://github.com/WannaC77/nanostage-mcp)**（纳米级影棚舞台）再把这份经过核验的蓝图搬上 Cycles 物理光影舞台。

> **先核规范（`MolSpec`），再上舞台（`NanoStage`）。**（工具前缀保留 `pm_*`，直觉对应 PyMOL 后端。）

## 核心定位：让思想精准可视化，而不是冒充“自动发明”

本工具的唯一目标：**可靠地把你的科学想法画准、画清、画漂亮**。  
它**不用于**宣称从头发现新药或替代自由能计算/湿实验；所有写进图里或正文里的距离、π–π 夹角、盐桥、空间位阻、成药性指标与对接打分，都只作为**机制表达的严谨佐证**，且全部由程序计算并附自动化断言。

## 与 `nanostage-mcp` 的分工

- **`molspec-mcp`（本仓库）**：精确结构审计、相互作用定量表、中文避让标注机制图、SAR 2D 高亮对照、配体位阻/对接预检、导出真 SES `.obj` 与 `scene_manifest.json`。
- **`nanostage-mcp`**：读取 `scene_manifest.json`（v1.0）渲染封面级 Cycles 3D 复合物图，并负责脂质体/PEG 化隐形脂质体/胶束等跨尺度纳米载体建模。

两个仓库**零代码耦合、各自独立 `.venv`、按需单独启用**。

## 效果图示例

| MCS 母核对齐 SAR 高亮对比（`pm_sar_grid`） | 1K4T 结构机制图（`pm_figure`） |
| :---: | :---: |
| ![SAR 对照图示例](docs/images/sar_demo.png) | ![PyMOL 全景示例](docs/images/pymol_overview_demo.png) |

## 快速安装

```bash
git clone https://github.com/WannaC77/molspec-mcp.git
cd molspec-mcp
python -m venv .venv
.venv/Scripts/python.exe -m pip install -e .
# 如需可选分子对接工具 pm_dock：
.venv/Scripts/python.exe -m pip install -e ".[docking]"
```

PyMOL 请单独安装在 conda 环境（如 `conda create -n molviz -c conda-forge pymol-open-source`）；可通过环境变量 `PYMOL_EXE`、`VINA_EXE`、`MOLSPEC_MCP_WORKDIR` 覆盖默认探测路径。

## 21 个 MCP 工具一览

- **环境层**：`pm_info`、`pm_env`、`pm_presets`
- **结构事实层**：`pm_audit`、`pm_interactions`、`pm_site`、`pm_query`
- **预检与药化层**：`pm_ligand`、`pm_ligand_fit`、`pm_drug_profile`、`pm_sar_grid`、`pm_dock`
- **出图与导出层**：`pm_figure`、`pm_structure_2d`、`pm_compose`、`pm_export_surface`、`pm_export_manifest`
- **质检与兜底层**：`pm_qa`、`pm_check`、`pm_diff`、`pm_script`

## 设计亮点（防翻车机制）

1. **零弹窗无头渲染**：统一走 `pymol -cq`，适合批量脚本与 Agent 调度。
2. **纯 Python Jacobi 环法向**：绕开 Windows PyMOL 内置 NumPy `svd` 崩溃，且彻底与原子排列顺序无关。
3. **严格盐桥 + 双轨芳环判别**：绝不把主链原子当盐桥，也不把饱和六元环当芳环。
4. **中文标注走 PIL 引线避让层**：告别 PyMOL `□□□` 豆腐块中文，支持 214 个色标锚点零碰撞。
5. **像素级 QA + 复现断言**：`pm_qa` 检查覆盖率/裁切/遮挡/WCAG 对比度/红绿色盲安全；`pm_diff` 以 `pixels_differing == 0` 判定复现。
6. **世界坐标 SES 导出**：导出 `.obj` 前强制单位视图矩阵，避免 PyMOL `cmd.reset()` 偏移场景原点。

## 许可

MIT License — © 2026 WannaC77。
