"""连接共享 GUI MATLAB 会话，运行 sva_selftest.m 并回读跨实现核对结果。

前置（本机 matlab -batch 受 License Manager Error -5201 限制，必须走共享会话）：
    1. 在已打开的 GUI MATLAB 命令窗口执行一次： matlab.engine.shareEngine
    2. 用装了 MATLAB Engine for Python 的解释器运行本脚本
       （本机为 data/raw/Sentinel-L0条带/.venv/Scripts/python.exe）

用法：
    python src/sidelobe/run_sva_engine.py                  # 连最近发现的共享会话
    python src/sidelobe/run_sva_engine.py MATLAB_12345    # 连指定名称的会话

与 src/autofocus/run_autofocus_engine.py 采用同一套调用约定；
区别是这里不调用 eng.quit()，避免误关用户正在使用的 GUI MATLAB。
"""

import json
import os
import sys

import matlab.engine

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
OUT = os.path.join(ROOT, "results", "metrics", "sidelobe_matlab_crosscheck.json")
DIARY = os.path.join(HERE, "sva_run_diary.txt")


def main():
    name = sys.argv[1] if len(sys.argv) > 1 else None
    print("[1/4] 查找共享 MATLAB 会话 ...", flush=True)
    if name:
        sessions = [name]
    else:
        sessions = matlab.engine.find_matlab()
        if not sessions:
            raise SystemExit(
                "未发现共享 MATLAB 会话。请先在 GUI MATLAB 命令窗口执行:\n"
                "    matlab.engine.shareEngine\n"
                "（命令行 matlab -batch 会报 License Manager Error -5201）"
            )
    print("    可用会话:", sessions, flush=True)
    eng = matlab.engine.connect_matlab(sessions[0])

    print("[2/4] 切换目录并运行 sva_selftest ...", flush=True)
    eng.cd(HERE, nargout=0)
    eng.eval("diary('%s');" % DIARY.replace("\\", "/"), nargout=0)
    try:
        eng.run("sva_selftest", nargout=0)
    finally:
        eng.eval("diary off", nargout=0)

    print("[3/4] 回读核对结果 ...", flush=True)
    if os.path.exists(OUT):
        with open(OUT, encoding="utf-8") as f:
            data = json.load(f)
        print(json.dumps(data, ensure_ascii=False, indent=2))
        print("\n全部检查通过:", data.get("all_ok"))
        if not data.get("all_ok"):
            raise SystemExit(1)
    else:
        print("未找到", OUT, "；自测输出见日记", DIARY)
        raise SystemExit(1)

    print("[4/4] 断开连接（GUI MATLAB 保持运行）。")
    del eng


if __name__ == "__main__":
    main()
