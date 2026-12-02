"""Generate the J report and augment the geometry-only K handoff at closeout."""
import statistics

import msvcrt

from reduce_j import ROOT, GATE_DB, table
from native_j import PHASE, digest, now, processes, read, save


def fmt(value, digits=5):
    if value in (None,""):
        return "—"
    return f"{float(value):.{digits}f}"


def subsection_581(out, field, by):
    select=lambda variant,scope,traversal="A_forward": by.get(("G4",581,traversal,variant,scope,"end"),{})
    old,new,fine=map(lambda name:select(name,"fund"),("base","aligned","aligned_fine"))
    out += [
        "## Event 581",
        "",
        "G4 事件 581 是两段同向同号 R15 mm 圆弧。路由 723、743 的真实交叉站位分别为 "
        "39.976309 和 67.206057 mm，圆弧在交叉点的原向曲率均为 +0.0666667 mm⁻¹。"
        "急角为 5.153763°，A 路由正向入射时，B 的同向传播对应原路由 P3。"
        "两臂共面于 0.175 mm。最近的曲率接头大于 6.78 mm，最近的升降结构边界大于 35.13 mm。"
        "7 μm 中心线分离阈值给出约 155.85 μm 的 A 臂交互区全长，14 μm 阈值给出约 311.71 μm。"
        "二者用于确定几何端口范围。标称源端与出射面距交叉约 288 μm。",
        "",
        "### 入射与参考",
        "",
        "每个配置含真实交叉 C、同形隔离主臂 C₀、同角度直线交叉 S、隔离直主臂 S₀。"
        "B 支路在隔离模型中设为不活动，保留相同的虚拟 B 投影位用来读背景。"
        "各模型保留入射横窗线性功率、A 臂三项模功率、出射横窗功率及 B 臂标量读数。"
        "主臂与支臂用各自的精确圆弧在传播平面内重建。边界与波长等设置随 deck 和案例记录保存。",
        "",
        r"各组先算 \(T=P_{\text{out},A}/P_{\text{in,window}}\)，再算真实交叉 \(IL_C=-10\log_{10}(T_C/T_{C_0})\) "
        r"与直线参考 \(IL_S=-10\log_{10}(T_S/T_{S_0})\)。差值 \(IL_C-IL_S\) 称为配对交叉差值。"
        r"它与隔离主臂差 \(-10\log_{10}(T_{C_0}/T_{S_0})\) 的和，等于原始交叉透过差 "
        r"\(-10\log_{10}(T_C/T_S)\)。历史归一化使用入射基模，两同形成员的入射值相同，因此配对比值与此处一致。",
        "",
        "| 配置 | 模式 | 真实附加 IL (dB) | 直线附加 IL (dB) | 配对差 (dB) | 隔离臂差 (dB) | 原始交叉透过差 (dB) |",
        "|---|---|---:|---:|---:|---:|---:|",
    ]
    variants=("coarse","base","fine","aligned_coarse","aligned","aligned_fine","aligned_step",
              "aligned_window","aligned_pade","aligned_ports","aligned_normal_width","odd_launch","aligned_odd_launch",
              "tilted_same_frame")
    for variant in variants:
        for scope in ("fund","same_pol_guided"):
            r=select(variant,scope)
            if not r:
                continue
            numeric=[fmt(r.get(k)) for k in ("real_excess_il_db","straight_excess_il_db","delta_crossing_db",
                                             "isolated_arm_real_minus_straight_db","raw_real_minus_straight_db")]
            out.append(f"| {variant} | {scope} | "+" | ".join(numeric)+" |")
    if old and new:
        out+=["", f"历史基准复核的曲线/直线附加基模损耗分别为 {fmt(old['real_excess_il_db'])} / "
               f"{fmt(old['straight_excess_il_db'])} dB，差值 {fmt(old['delta_crossing_db'])} dB。"
               "交叉切向坐标下把平直模场注入局部倾斜的 A 臂，曲线首个原生截面的基模为 "
               f"{fmt(old['real_cross_P_in_M0'],7)}，第一高阶模为 {fmt(old['real_cross_P_in_M1'],7)}。"
               "用入射端切向重建同一段局部曲线后，入射基模为 "
               f"{fmt(new['real_cross_P_in_M0'],7)}，第一高阶模为 "
               f"{float(new['real_cross_P_in_M1']):.3e}。在同一 0.175 μm 网格下，"
               f"基模差变为 {fmt(new['delta_crossing_db'])} dB。"
               "这说明历史差值强烈依赖所激励的模式及参考传播。坐标转动也改变了横网格中的斜率，"
               "因此剩余差值需结合网格、端口和场投影灵敏度解读。"]
    tilted=select("tilted_same_frame","fund")
    if tilted and tilted["il_eligible"]=="True":
        out+=["", "在保持原始交叉切向坐标和原始圆弧网格不变的控制中，BeamPROP 明确设置侧向发射倾角。"
                  f"实测入射基模为 {fmt(tilted['real_cross_P_in_M0'],7)}，第一高阶模为 "
                  f"{float(tilted['real_cross_P_in_M1']):.3e}，基模配对差为 {fmt(tilted['delta_crossing_db'])} dB。"]
    odd=select("odd_launch","same_pol_guided")
    odd_aligned=select("aligned_odd_launch","same_pol_guided")
    if odd:
        out+=["",f"历史坐标的第一高阶模激励，在曲线首截面读得 M1 {fmt(odd['real_cross_P_in_M1'],6)}，"
                  f"而直线首截面 M1 为 {fmt(odd['straight_cross_P_in_M1'],6)}。这一发射对照只用于识别模失配。"]
    if odd_aligned:
        out+=["",f"切向对齐的第一高阶模激励，曲线/直线首截面 M1 为 "
                  f"{fmt(odd_aligned['real_cross_P_in_M1'],6)} / {fmt(odd_aligned['straight_cross_P_in_M1'],6)}。"
                  "曲线与直线入射仍存在模失配，因此只保留这组导模差作为诊断。基模通过线性功率近零时，验证表和复场核查都留空对应比值损耗。"]
    if fine:
        out+=["", f"切向对齐的细网格（0.125 μm）给出基模 {fmt(fine['delta_crossing_db'])} dB。"
               f"三项同偏振保留导模的对应读数为 {fmt(select('aligned_fine','same_pol_guided').get('delta_crossing_db'))} dB。"]
    out+=["", "### 端口、反向入射与曲率反事实", "",
          "| 比较 | 模式 | 真实附加 IL (dB) | 直线附加 IL (dB) | 配对差 (dB) |",
          "|---|---|---:|---:|---:|"]
    for traversal,variant,ports in (("A_forward","aligned_fine",("separation_15um","separation_20um")),
                                    ("A_reverse","aligned",("end",)),
                                    ("A_reverse","aligned_fine",("end",)),
                                    ("B_sign_flip","aligned",("end",))):
        for scope in ("fund","same_pol_guided"):
            for port in ports:
                r=by.get(("G4",581,traversal,variant,scope,port))
                if r:
                    out.append(f"| {traversal}/{variant}/{port} | {scope} | {fmt(r['real_excess_il_db'])} | "
                               f"{fmt(r['straight_excess_il_db'])} | {fmt(r['delta_crossing_db'])} |")
    out+=["",
          "15/20 μm 标签指直线切向参考在目标截面的中心线间距。各原生监测截面的实际 z 和 A 臂弧长见验证表。"
          "可在相同发射下逐截面对照，延长窗口另行改变源站位与收端站位。"
          "反向算例从 A 的大站位端重新入射，并在新的正传播坐标中重建两臂。"
          "B 曲率翻号试验保持交叉点和切向并改变 B 的真实中心线，是同一事件的反事实。"
          "反向入射可比较两个发射方向的单向重建结果，方向反射、逆向串扰及互易性功率闭合仍缺少双向场和归一化通道。"]
    extended=select("aligned_ports","fund")
    if extended:
        out+=["",f"延长端口把真实–直线配对基模差移到 {fmt(extended['delta_crossing_db'])} dB，"
                  f"同偏振保留导模移到 {fmt(select('aligned_ports','same_pol_guided').get('delta_crossing_db'))} dB。"
                  "这组控制同时变更源和收端站位，与上表固定源位置的截面扫描配合使用。"]
    if field:
        out+=["", "### 复数场交叉复核", "",
              "复数末场用按端口中心和倾角投影的双臂场一起拟合。"
              "同时用已归档的 R15 mm 弯曲 FemSIM 基模替换直参考基模，并记录 Gram 矩阵和残差。"
              "三项系数平方和在弯曲基模的混合基底下有非正交性，只用作参考灵敏度。"
              "标量复振幅、窗口尺度、拟合残差及归一化见 [field_checks_j.json](field_checks_j.json)。"]
        group=field.get("quartets",{}).get("G4_581_A_forward_aligned_fine",{})
        if group.get("straight_cubic") and group.get("bent_fundamental_cubic"):
            straight=group["straight_cubic"]
            bent=group["bent_fundamental_cubic"]
            metric="crossing_excess_db"
            out+=["", "切向对齐细网格下，正确倾角的场拟合给出基模配对差 "
                   f"{fmt(straight['A_fund'][metric])} dB，使用弯曲基模时为 "
                   f"{fmt(bent['A_fund'][metric])} dB。三模相干子空间的功率积分给出 "
                   f"{fmt(straight['A_coherent_scalar_subspace'][metric])} 和 "
                   f"{fmt(bent['A_coherent_scalar_subspace'][metric])} dB。"
                   "在含弯曲基模的非正交参考中，直接相加系数平方会丢失交叉项，"
                   f"该和所得差值为 {fmt(bent['A_three_scalar_templates'][metric])} dB，仅用于诊断。"]


def report():
    ver=read(ROOT/"J_verification.json")
    handoff=read(ROOT/"K_HANDOFF.json")
    cases=table(ROOT/"curvature_effect_validation.csv")
    field=read(ROOT/"field_checks_j.json") if (ROOT/"field_checks_j.json").is_file() else {}
    fit=table(ROOT/"independent_model_validation.csv")
    sensitivity=table(ROOT/"modal_sensitivity_summary.csv")
    by={(r["scheme"],int(r["event_id"]),r["traversal"],r["variant"],r["mode_scope"],r["port_selection"]):r for r in cases}
    endpoints=[r for r in cases if r["port_selection"]=="end"]
    candidates=[r for r in endpoints if r["evidence_state"]=="engineering_candidate"]
    summary=ver["resource_summary"]
    probe=read(ROOT/"resource_response_checks.json") if (ROOT/"resource_response_checks.json").is_file() else []
    prefix="最终核查" if ver["final"] else "阶段核查"
    out=[
        "# Phase 5 J　真实交叉曲率与结构联合研究",
        "",
        f"BeamPROP 复核了 Event 581 的历史基模差。切向对齐后，入射模式组成和配对差值均明显改变。"
        f"{prefix}记录 {ver['complete_groups']} 组完整四联对照和 {ver['paired_meter_rows']} 条模式与端口观测。"
        f"正式 v2.0 新增入库 {ver['formal_admitted_rows']} 条，保留 {len(candidates)} 条可复核的标量工程候选。",
        "",
        "## 来源与样本",
        "",
        "工作树和远端 main 核对在提交 922eb87d3aa174afe2ff72b4132c88d77dbf3cf3。"
        "Phase 5 在本地工作树尚未跟踪。Task J 读取 Phase 5 A 的几何索引及冻结路线，"
        "H 的 7.5°、12.5°、25° 有六条 A 级同层直线相对插损证据。I 的 FullWAVE 绝对方向功率仍未通过校准，"
        "四项浅角标量切向前向证据的适用几何是切向模型。"
        "名义条件为 1310 nm、7 μm × 7 μm 阶跃芯区、ncore 1.5065、nclad 1.5000、"
        "最小半径 15 mm、50 μm 层距和占用宽度。局部附加损耗模型把材料虚部设零，"
        "路由名义传播损耗 0.05 dB/cm 单独计入。原生 FemSIM 模式从指定原始仿真目录读取，源及 deck 的哈希随案记录。",
        "",
        "FINAL v1 的接口曾基于两个横网格差异把 581 作为事件专用 B 级候选，并把其差值用于浅角同号类别的敏感性。"
        "J 复核增加了入射、隔离臂、独立复场和端口条件，当前离散模型将历史比较限定为原配置。"
        "既有冻结归档继续承担其原版本的可追溯性。",
        "",
        f"解析重建 {handoff['counts']['verified_crossings']:,} 个 G4 与变半径方案的真实同层事件。"
        "盘点使用有序直/圆弧分类、原路线向符号、相等或不同半径、接头及升降结构的弧长距离。"
        "正曲率对应按路由递增方向从上看逆时针转向。把 B 轴按传播方向对齐时，"
        "P4 的 B 向切向和曲率符号同时反向。在几何名册记录两套符号。",
        "",
        "| 样本 | 角度 (°) | 结构和选择理由 |",
        "|---|---:|---|",
    ]
    geometry={(r["scheme"],int(r["event_id"])):r for r in table(ROOT/"geometry_inventory.csv")}
    for f in read(ROOT/"solver_frames_j.json"):
        geo=geometry.get((f["scheme"],int(f["event_id"])),{})
        reason=geo.get("selection_reason","").replace("|","/")
        out.append(f"| {f['scheme']}:{f['event_id']} | {abs(float(f['theta_b_deg'])):.5f} | {geo.get('structure_ordered','')}。{reason} |")
    out+=["", "同曲率符号同时有实际和反事实对照。有序直圆弧和圆弧直线应分别查阅。"
          "G4:138、857、610 满足频次或对准覆盖筛选，光学列留空。精确曲率接头事件与近升降事件目前只具几何证据。", ""]
    subsection_581(out,field,by)
    out+=["", "## 独立样本和工程候选", "",
          "保留三类口径。基模取 M0 线性重叠功率。同偏振保留导模取 M0–M2 的标量功率和。"
          "全矢量导模功率需要双方偏振及端口法向的矢量归一化，当前为 E。"
          "B 的标量重叠读数和隔离背景可在原始表核查，未校准方向串扰量保持 E 和空值。",
          "",
          "| 事件/入射 | 模式 | 网格 (μm) | 真实 / 直线 (dB) | 配对差 (dB) | 同入射观测范围 (dB) | 细–基网格变化 (dB) | 等级 |",
          "|---|---|---:|---:|---:|---:|---:|---|"]
    for r in candidates:
        out.append(f"| {r['scheme']}:{r['event_id']}/{r['traversal']} | {r['mode_scope']} | {r['grid_um']} | "
                   f"{fmt(r['real_excess_il_db'])} / {fmt(r['straight_excess_il_db'])} | {fmt(r['delta_crossing_db'])} | "
                   f"[{fmt(r['min_observed_difference_db'])}, {fmt(r['max_observed_difference_db'])}] | "
                   f"{fmt(r['fine_to_base_difference_change_db'])} | {r['evidence_grade']} |")
    out+=["",
          "这组候选只用于所列同层交叉局部模型、发射态和投影条件。宽范围也包括历史入射设置的变化，"
          "网格误差单列。B 级可支持工程灵敏度分析。正式验收仍保留逐项数值尺度 0.005 dB，"
          "同组协议还要求独立网格、传播步、窗、端口以及模式参考的复核。"
          "单因素变化的绝对值及合计见 [modal_sensitivity_summary.csv](modal_sensitivity_summary.csv)。"
          "宽角、接头、升降、方向串扰、偏振转换及绝对全矢量功率没有达到相应覆盖。",
          ""]
    for r in sensitivity:
        if r["scheme"]=="G4" and r["event_id"]=="581" and r["traversal"]=="A_forward" and r["main_variant"]=="aligned_fine":
            out.append(f"Event 581 {r['mode_scope']} 的已测单因素变化合计为配对差 "
                       f"{fmt(r['ofat_sum_db'])} dB、真实交叉附加损耗 {fmt(r['observed_real_excess_ofat_sum_db'])} dB。")
            port_checks=[abs(float(by[("G4",581,"A_forward","aligned_fine",r["mode_scope"],p)]["delta_crossing_db"])
                             -float(by[("G4",581,"A_forward","aligned_fine",r["mode_scope"],"end")]["delta_crossing_db"]))
                         for p in ("separation_15um","separation_20um")
                         if ("G4",581,"A_forward","aligned_fine",r["mode_scope"],p) in by]
            if port_checks:
                out.append(f"同一网格移动至所列较近收端截面时，最大差值变化为 {max(port_checks):.5f} dB。")
    usable=[r for r in fit if r["curvature_abs_error_db"]]
    if usable:
        for scope in ("fund","same_pol_guided"):
            m=[r for r in usable if r["mode_scope"]==scope]
            if m:
                e=[float(r["curvature_abs_error_db"]) for r in m]
                z=[float(r["zero_correction_abs_error_db"]) for r in m]
                out.append(f"{scope} 在 {len(e)} 个逐事件留出试验中的曲率修正模型最大绝对误差 "
                           f"{max(e):.5f} dB、中位误差 {statistics.median(e):.5f} dB。"
                           f"同角度直线零修正基线的最大和中位误差分别为 {max(z):.5f}、{statistics.median(z):.5f} dB。"
                           f"修正模型有 {sum(x>GATE_DB for x in e)}/{len(e)} 个留出样本超过 0.005 dB。")
    out+=["", r"尝试的连续修正项为 \(a|\kappa_A+\kappa_B|/\sin\theta\)，每次只在其余独立真实事件中估计系数。"
          "曲率符号反事实和反向入射不增加独立事件数。现有留出样本无法验证跨结构、方向及模式的完整连续模型，"
          "后续使用离散事件键。XT 仍无可靠方向校准数据用于拟合。",
          "",
          "## 执行与交接",
          "",
          f"原生队列从一个求解器先导开始，实际同时观测求解进程峰值为 {summary.get('peak_simultaneously_sampled','—')}。"
          f"记录 {summary.get('samples',0)} 个资源样本。整机 CPU 中位/峰值为 "
          f"{fmt(summary.get('cpu_median_percent'),1)}% / {fmt(summary.get('cpu_max_percent'),1)}%，"
          f"空闲内存最低 {fmt(summary.get('min_available_gib'),2)} GiB，"
          f"单进程 RSS 峰值 {fmt(summary.get('max_per_process_gib'),3)} GiB，"
          f"磁盘空闲最低 {fmt(summary.get('min_free_disk_gib'),2)} GiB。"
          "实测 BeamPROP 工作线程超过命令行请求，恢复后每个求解进程使用独立的逻辑 CPU 子集，未修改整机设置。"
          f"启用进程限额后，CPU 中位/峰值为 {fmt(summary.get('capped_cpu_median_percent'),1)}% / "
          f"{fmt(summary.get('capped_cpu_max_percent'),1)}%，超过 80% 的样本 "
          f"{summary.get('capped_cpu_over_80_samples',0)}/{summary.get('capped_samples',0)}。",
          "",
          "算例有独立路径与日志，哈希包含软件二进制、deck、命令和模式文件。"
          "单键最多两次原生尝试。先导的四个末点因初版把监测采样间距误当步长而被标记，"
          "现以原文件哈希、单调监测轨迹及 2 μm 监测步验收并留有复核文件。"
          "每例写入执行索引和断点，ISO 时间、资源及原生求解器状态可在日志复核。"
          "原生日志提示默认 3D Padé 实现带近似。报告的阶数变化按实测读数解释。"
          "阶段 J 的 FullWAVE 启动数为零。I 未解决的绝对功率与方向门限继续保留。",
          "",
          f"K 交接含本次重建方案的 {handoff['counts']['adjacent_pairs']:,} 对相邻同层交叉。"
          "交接给出实际事件、共同路由、站位序、每对弧长间隔、两套交互窗口边缘间隙和中间曲率接头或升降。"
          "短间隔示例为 G4:72→73 的 105.673 μm，以及变半径 690→684 的 52.050 μm。"
          "窗口几何阈值为 7/14 μm，低于扫描步的短间断有漏检可能。K 尚未启动。",
          "",
          "## 数据索引",
          "",
          "- [正式数据库](real_crossing_database_v2.csv)",
          "- [配对验证、原始线性功率和工程候选](curvature_effect_validation.csv)",
          "- [离散模型及准入范围](crossing_geometry_model.json)",
          "- [验证记录](J_verification.json)",
          "- [K 交接](K_HANDOFF.json)",
          "",
          "重算既有结果使用 python -B reduce_j.py 和 python -B report_j.py。"
          "恢复原生队列使用 RESUME_PHASE5.ps1，按 pilot、event581、independent、launch_control 指定批次。"

          "CHECK_STATUS.ps1 提供共享锁和进程状态。"
    ]
    if probe:
        rsp=[r["cli_response_ms"] for r in probe]
        out+=["",f"两算例运行期间，三次状态命令返回时间为 {min(rsp):.0f}–{max(rsp):.0f} ms。"
                  "该记录对应命令行状态查询。"]
    if ver["final"]:
        out+=["",
              f"结束时锁已重新获取并释放，活动光学求解进程 {len(ver['beamprop_alive_after_final_lock_release'])} 个。"
              f"原生计划中有 {len(ver['unattempted_native_cases'])} 项未启动，"
              f"{len(ver['unverified_or_failed_native_cases'])} 项缺少有效结果。"
              "相关案例标识和原始产物哈希列在验证记录中。"]
    path=ROOT/"REAL_GEOMETRY_CROSSING_REPORT.md"
    temp=path.with_suffix(".tmp")
    temp.write_text("\n".join(out)+"\n",encoding="utf-8")
    temp.replace(path)
    if ver["final"]:
        required=("REAL_GEOMETRY_CROSSING_REPORT.md","real_crossing_database_v2.csv",
                  "curvature_effect_validation.csv","crossing_geometry_model.json","J_verification.json",
                  "field_checks_j.json","K_HANDOFF.json","geometry_inventory.csv","k_neighbor_intervals.csv")
        if processes() or any(not (ROOT/name).stat().st_size for name in required):
            raise ValueError("Deliverables incomplete or active native solver at shutdown")
        with (PHASE/".phase5_queue.lock").open("r+b") as lock:
            msvcrt.locking(lock.fileno(),msvcrt.LK_NBLCK,1)
            try:
                checkpoint=read(PHASE/"checkpoint.json")
                if processes() or checkpoint["task_J"]["scheduler_pid"] is not None:
                    raise ValueError("Final task lock acquired with an unexpected scheduler or solver")
                item=checkpoint["task_J"]
                item.update(status="delivered",updated_utc=now(),output_sha256={name:digest(ROOT/name) for name in required},
                            K_started=False)
                save(PHASE/"checkpoint.json",checkpoint)
                save(ROOT/"native_queue_summary.json",item)
            finally:
                lock.seek(0)
                msvcrt.locking(lock.fileno(),msvcrt.LK_UNLCK,1)


if __name__=="__main__":
    report()
