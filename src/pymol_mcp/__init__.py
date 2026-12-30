"""PyMOL MCP 插件（server name: `pymol`）。

只负责 PyMOL 这一条链。Blender 的事一律不在这里做——要看渲染/几何请用 `blender` 插件。

默认零窗口：所有任务走 `pymol -cq script.py`。
RPC 只作为可选交互通道（`pm_gui_start`），会真的开窗口，供人看图用。
"""

__version__ = "0.2.0"
