# 安装 BioPredict 为 DSH 插件

插件已完整实现。仓库地址：<https://github.com/8cheh/biopredict>。

---

## 一、安装 Python 依赖（必需）

```powershell
cd <你的克隆目录>\biopredict
python -m venv .venv
uv pip install --python .venv\Scripts\python.exe -r requirements.txt
```

没有 uv 就用 pip：

```powershell
.venv\Scripts\python.exe -m pip install -r requirements.txt
```

> 若 pip 报 `PermissionError`（沙箱拒绝写系统临时目录），先设：
> ```powershell
> $env:TEMP="$PWD\.tmp"; $env:TMP="$PWD\.tmp"
> ```

验证：

```powershell
$env:PYTHONPATH="$PWD\python"
.venv\Scripts\python.exe -m biopredict.cli run --query "阿司匹林" --domain "心血管"
```

---

## 二、挂载到 DSH profile

插件已是标准 DSH 插件结构（`package.json` 带 `dsh.bundle.patch`、`cordis.patch.yml`、`index.js` 导出 `name`/`inject`/`apply`）。

### 方式 A：用插件管理器（推荐）

在 DSH 里让它安装本地插件（把路径换成本机克隆目录）：

```
plugin_manager action="install_bundle" target="link:D:/path/to/biopredict"
```

或直接编辑 profile 配置。

### 方式 B：手动编辑（改两个文件）

编辑你的 DSH profile 的 `package.json`（例如 `C:\Users\<你>\.dsh\profiles\desktop\package.json`）：

**1. 在 `dependencies` 里加一行**（注意是正斜杠）：

```json
"biopredict": "link:D:/path/to/biopredict"
```

**2. 在 `dsh.profile.bundles` 数组里加一项**：

```json
"biopredict"
```

改完后大致是这样（节选）：

```json
{
  "dependencies": {
    ...原有的...
    "biopredict": "link:D:/path/to/biopredict"
  },
  "dsh": {
    "profile": {
      "bundles": [
        ...原有的...
        "biopredict"
      ]
    }
  }
}
```

**3. 在 profile 目录里安装依赖，建立软链**：

```powershell
cd <你的 DSH profile 目录>
pnpm install
```

**4. 重启 DSH**（或重新加载 profile）。

### 验证挂载成功

新会话里：

```
biopredict action="doctor"
```

应返回环境自检结果。也可用：

```
biopredict action="stages"
```

列出六个步骤。若工具未出现，检查 DSH 日志里有没有 `biopredict: cannot load @deepseek-ai/dsh-tools` —— 那是 hostImport 的 anchor 解析失败，说明插件不是从 profile 的 `node_modules` 加载的。

---

## 三、使用

```
biopredict action="run" query="阿司匹林" domain="心血管"
biopredict action="run" query="CC(=O)Oc1ccccc1C(O)=O"
biopredict action="status"
biopredict action="step" step="functional" run_dir="artifacts/aspirin"
```

产物在 `<克隆目录>/artifacts/<药名>/`，主交付物是 `report.html`（浏览器直接打开）和 `report.pdf`。

---

## 四、卸载

从 `package.json` 的 `dependencies` 和 `dsh.profile.bundles` 里删掉 `biopredict` 那一行，然后 `pnpm install`，重启 DSH。

---

## 附：插件暴露的三个面

| 面 | 名称 | 作用 |
|---|---|---|
| tool | `biopredict` | 跑流水线 / 单步重跑 / 查状态 / 环境自检 |
| skill | `biopredict` | 汇报规矩（预测值标算法、副作用三类分、空白不编造） |
| prompt | `biopredict` 卡 | 让 agent 知道有这个工具，以及汇报纪律 |

三者都注册在 `index.js` 的 `apply()` 里，无需额外配置。
