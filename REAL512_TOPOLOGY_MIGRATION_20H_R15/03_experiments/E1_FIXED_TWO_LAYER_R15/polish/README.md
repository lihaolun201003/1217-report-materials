# E1 逐轮修复检查点

- 数字目录 1、2 保存首次实现 512 路合法几何时两个接口的最终检查点。
- epoch_1、epoch_2、epoch_3 保存随后按相同种子从 471 路检查点重跑的各轮最终几何、运行时和分类统计。
- 最终 E1 独立验收读取重跑导出，两次完整导出字节相同。证据见 [05_validation/replay_verification.json](../../../05_validation/replay_verification.json)。
