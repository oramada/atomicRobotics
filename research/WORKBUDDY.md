# Atomic Robotics — WorkBuddy 执行约束

**沟通语言**：给 WorkBuddy 的提示词、任务说明和给 Philip 的进度、报错、结论都用易懂的中文。专业名词可保留英文，首次用一句中文解释。代码、命令、公式和文件名保留原样。给 Omar 的英文交接和英文账本照旧，另用中文告诉 Philip：做了什么、发现了什么、哪里卡住了。

Philip 和 Omar 决定科学问题、方法变更与发表；审阅者下任务、独立复算、追加裁决；WorkBuddy 只执行已指定任务。只在本目录工作。主稿是作者确认的正式长版 LaTeX，源文件只读。短稿和视频稿不能替代主稿。未经两位作者允许不向其他服务发送材料，不提交或同步 Overleaf，不执行来源不明的代码。

## 强制账本

Philip 在本目录独立 PowerShell 中运行 `python ledger.py serve`，窗口显示 READY 后保持开启。结束工作且所有事件有回执后，Philip 才可 Ctrl+C。WorkBuddy 不得停止或更改记录器、直接编辑账本、删除、重命名、截断、覆盖、还原或重写任何历史。Windows 文件锁在记录器运行时阻止其他普通程序写入及删除账本；不是防管理员或同权限恶意进程的永久存储。每轮结束由 Philip 将账本和本轮完整证据另存到执行者不可写的版本化备份。

读取规则和任务后，第一步必须执行 `python ledger.py add WB T001 START "Scope: source check and isolated pair pilot"`。每次等到返回 OK 和事件编号才继续。命令中的 WB、T001、事件类型和英文内容按实际替换。不能写入、记录器离线、缺回执、前次未结束或发现历史异常：立即停下告知 Philip，不自行修账。重启后先对照最后回执和遗留产物，缺口标 GAP，不能当作连续记录。

- 任务内每项操作都记：每次读取及定位、讨论、决定、文件创建、代码版本、命令、测试、数据变换、出错、中断、重试和意外发现。操作前 PLAN（目的、预期、验收线、输入版本、命令），操作后 OBS/FAIL（实际行为、时间、退出码、原始输出位置、差异）。批处理逐例写原始表并索引。记录账本操作本身不递归记账。不得事后只补成功摘要。
- 每次尝试使用新的 `runs/T001/a001/` 等目录，旧目录绝不修改。保存代码快照、环境/依赖、配置、种子或 deterministic、全部原始数据、stdout/stderr、处理脚本、派生表和图、失败及排除原因、重跑命令。大文件以相对路径和 SHA256 清单入账，清单自身摘要入账。不要记录凭据或无关隐私。事件正文用单行英文，长内容放有版本的附件。
- 每条新方法、新实验、改参数建议记 PROPOSAL，不得看过结果再改原判据。纠错用 CORRECTION 引用原事件编号。证据分 SOURCE、OBSERVED、INFERENCE、UNKNOWN。发现矛盾先保留最小复现，不替作者选新物理模型。不能写作已有论文结论。
- 结束追加 BLOCKED 或 READY_FOR_REVIEW，附英文交接：Question / Source / Method / Expected vs observed / First discrepancy / Reproduce / Evidence / Question for Omar。审阅人另记 REVIEW，给出复现结果、可支持的结论与下一步。未复核不入正文。账本不自动监听应用；只有收到回执的记录才入账，审阅须对照操作历史与产物，缺失标 GAP。
