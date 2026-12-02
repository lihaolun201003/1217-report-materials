"""Render the K report and minimum L handoff from the checked native results."""
import argparse
import csv
from collections import Counter
import json
import math
import statistics

from build_k import ROOT, PHASE, digest, read
from queue_g import save, now
from summarize import monitors


def records(name):
    with (ROOT/name).open(encoding="utf-8-sig", newline="") as src:
        return list(csv.DictReader(src))


def number(value, decimals=6, signed=False):
    if value is None or value == "":
        return "—"
    return format(float(value), f"{'+' if signed else ''}.{decimals}f")


def raw_number(value):
    if not value:
        return "—"
    power=float(value)
    return f"{power:.3e}" if abs(power)<1e-6 else f"{power:.9f}"


def comparison_row(row):
    controls = "+".join(row["control_cases"].split(";"))
    distances = " / ".join(number(x,3) for x in row["event_intervals_um"].split(";"))
    status = {"computed":"已配对","missing_matched_case":"缺配对数据"}.get(row["status"],row["status"])
    case = f"{row['variant']} / {row['joint_case']} 对 {controls}"
    return ("| " + " | ".join((row["family"], case, row["event_ids"].replace(";", "→"),
             distances,
             number(row["t_independent"]), number(row["t_joint"]),
             number(row["delta_il_db"],signed=True), row["evidence"], status)) + " |")


def paired_arc(cases):
    names=["cross_arc535_base_fwd_m0_"+suffix for suffix in ("R0","A")]
    rows=[]
    entries=[cases.get(k,{}) for k in names]
    if any(r.get("status") not in {"completed","cache_hit"} for r in entries):
        return [dict(status="pair_not_verified",grade="E",region=x,z_um=None,z_to_arc_start_um=None,metric=m,
                     q_ref=None,q_cross=None,t_cross=None,excess_il_db=None,ref_path=None,cross_path=None)
                for x in ("before_arc","after_150um_native_arc") for m in ("m0","tracked_sum","window_total")]
    reference, crossing=[ROOT/r["path"] for r in entries]
    meta=read(crossing/"case.json")
    z_arc=meta["following_arc_start_z_um"]
    ref=monitors(reference)[1]
    hit=monitors(crossing)[1]
    if ref.shape!=hit.shape or not (ref[:,0]==hit[:,0]).all():
        raise ValueError("Arc pair monitor stations disagree")
    pre=max(i for i,z in enumerate(ref[:,0]) if z<=z_arc-8)
    for region,i in (("before_arc",pre),("after_150um_native_arc",len(ref)-1)):
        for metric,col in (("m0",1),("tracked_sum",slice(1,4)),("window_total",4)):
            a=float(ref[i,col].sum()/ref[0,4])
            b=float(hit[i,col].sum()/hit[0,4])
            ratio=b/a if a>0 and b>0 else None
            rows.append(dict(status="matched_scalar_port_diagnostic",grade="D" if metric=="window_total" else "B",
                             region=region,z_um=ref[i,0].item(),z_to_arc_start_um=ref[i,0].item()-z_arc,
                             metric=metric,q_ref=a,q_cross=b,t_cross=ratio,
                             excess_il_db=-10*math.log10(ratio) if ratio is not None else None,
                             ref_path=entries[0]["path"],cross_path=entries[1]["path"]))
    return rows


def write_csv(name, rows):
    with (ROOT/name).open("w",encoding="utf-8",newline="") as dst:
        writer=csv.DictWriter(dst, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def thread_comparison(cases):
    keys=("pair417_pilot_fwd_m0_R0","pair417_thread_probe_fwd_m0_R0")
    locations=[cases.get(x,{}).get("path") for x in keys]
    if not all(locations):
        return None
    raw=[ROOT/x for x in locations]
    cases_json=[read(p/"case.json") for p in raw]
    runs=[read(p/"result.json") for p in raw]
    if not all(x["success"] for x in runs) or cases_json[0]["deck_sha256"]!=cases_json[1]["deck_sha256"]:
        return None
    return dict(requests=[x["arguments"][-1] for x in cases_json],
                wall_seconds=[x["seconds"] for x in runs],
                same_monitor_sha256=runs[0]["checksums"]["out.mon"]==runs[1]["checksums"]["out.mon"],
                paths=locations)


def native_resources():
    r=records("native_resource_usage.csv")
    cpus=[float(x["host_cpu_percent"]) for x in r]
    return dict(samples=len(r),cpu_min=min(cpus),cpu_median=statistics.median(cpus),cpu_max=max(cpus),
                samples_at_or_above_80=sum(x>=80 for x in cpus),
                minimum_memory_GiB=min(int(x["host_available_bytes"]) for x in r)/2**30,
                minimum_disk_GiB=min(int(x["disk_free_bytes"]) for x in r)/2**30,
                peak_rss_MiB=max(int(x["process_rss_bytes"]) for x in r)/2**20)


def report(snapshot=False):
    queue=read(ROOT/"native_queue_summary.json")
    cases=queue["native_cases"]
    geom=read(ROOT/"geometry_selection.json")
    rows=records("joint_comparison.csv")
    sens=records("numerical_sensitivity.csv")
    casc=read(ROOT/"incoherent_screen.json")
    verification=read(ROOT/"K_verification.json") if not snapshot else {}
    if not snapshot and verification["status"] != "verified_with_coverage_limits":
        raise ValueError("Final verification must pass before generating the final K report")
    arc_rows=paired_arc(cases)
    write_csv("post_crossing_arc.csv",arc_rows)
    resources=native_resources()
    counts=Counter(x["status"] for x in cases.values())
    good={name for name,x in cases.items() if x["status"] in ("completed","cache_hit")}
    ends=[x for x in rows if x["evaluation"]=="endpoint"]
    anchor=[x for x in ends if x["family"]=="pair417" and x["launch_mode"]=="0"
            and x["traversal"]=="1" and x["joint_case"]=="AB"]
    base=next((x for x in anchor if x["variant"]=="base" and x["metric"]=="receiver_m0"),{})
    anchor_m0=[x for x in anchor if x["metric"]=="receiver_m0" and x["delta_il_db"]]
    long_pair=next((x for x in ends if x["family"]=="pair743" and x["variant"]=="pilot" and
                    x["metric"]=="receiver_m0" and x["delta_il_db"]),{})
    long_note=(f"G4 的 6.714 mm 配对在初筛网格下保留 {number(long_pair['delta_il_db'],5,True)} dB "
               f"基模残差（{long_pair['evidence']}）。这是接近全体 G4 间距中位数的一个样本。"
               if long_pair else "")
    dB=[float(x["delta_il_db"]) for x in anchor_m0]
    base_sens=next((x for x in sens if x["group"]=="pair417_base_fwd_m0" and
                    x["metric"]=="receiver_m0" and x["joint_case"]=="AB"),{})
    tested=[x["variant"] for x in anchor_m0]
    k2_complete={(x["family"],x["joint_case"],x["control_cases"]) for x in ends
                 if x["metric"]=="receiver_m0" and x["delta_il_db"]}
    thread_probe=thread_comparison(cases)
    covered={}
    for row in ends:
        if not row["family"].startswith("pair") or row["joint_case"]!="AB" or row["metric"]!="receiver_m0":
            continue
        if row["traversal"]!="1" or row["launch_mode"]!="0" or not row["delta_il_db"]:
            continue
        key=(row["scheme"],row["main_route"],*row["event_ids"].split(";"))
        covered.setdefault(key,[]).append(row)
    optical=[]
    for val in records("geometry_coverage.csv"):
        key=tuple(val[k] for k in ("scheme","shared_route","event_1","event_2"))
        tested_here=covered.get(key,[])
        best=next((x for x in tested_here if x["variant"]=="base"),tested_here[0] if tested_here else None)
        optical.append(dict(scheme=key[0],shared_route=key[1],event_1=key[2],event_2=key[3],
            center_spacing_um=val["center_spacing_um"],selection_reasons=val["selection_reasons"],
            both_angles_le_25_geom_screen=val["both_angles_le_25_geom_screen"],
            status="matched_pair_observed" if best else "no_matched_pair_result",
            numeric_groups=";".join(r["group"] for r in tested_here), chosen_group=best["group"] if best else None,
            evidence=best["evidence"] if best else "E", chosen_m0_delta_db=best["delta_il_db"] if best else None))
    write_csv("optical_coverage.csv",optical)
    raw_endpoints=records("native_endpoints.csv")
    mode_columns=[(m, next((x for x in raw_endpoints if
                            x["job"]==f"pair417_base_fwd_m{m}_AB" and x["data_status"]=="verified_monitor"),{}))
                  for m in (0,1,2)]

    text=[
        "# Phase 5 K 多个邻近交叉的联合光学效应", "",
        *(["当前为执行中的证据快照。", ""] if snapshot else []),
        "## 结论", "",
        "本项检验既有逐路预算中的独立交叉损耗累加。对真实 G4 路线 417 的 341→342 双交叉，"
        f"在 402.710 μm 沿程间隔下，基线基模联合残差为 **{number(base.get('delta_il_db'),5,True)} dB**。"
        f"已计算的设置给出 {number(min(dB) if dB else None,5,True)} 至 "
        f"{number(max(dB) if dB else None,5,True)} dB。正值表示独立累加低估该组基模附加插损。"
        "该结果用于标量模型内的工程对照，适用范围为所列几何、输入模、边界与端口。", "",
        "独立累加和直接联合求解均给出有证据的工程对照。相同沿程间隔可对应不同交角、支路连接、"
        "模式和端口敏感度。" + long_note + "已测范围缺少对短间隔陡角与更广谱几何的数值覆盖，最小间隔建议留空。"
        "正式库新增验收行数为 0。", "",
        "## 真实事件与选样", "",
        "冻结工作树和远端 main 在执行前均核对到 `922eb87d3aa174afe2ff72b4132c88d77dbf3cf3`。"
        "J 交接的 2,549 个事件含 G4 1,283 个、变半径方案 1,266 个。沿主路增加弧长的相邻对分别为 "
        "1,919 和 1,885，合计 3,804。覆盖表逐对保留两次交角、曲率、共享线路、支路方向、顺序、几何边缘间隔和至接头/升降段距离。"
        f"分层覆盖保留 {len(geom['selected_pairs'])} 个优先候选。完成共同参考双交对照的沿程相邻对为 {len(covered)} / 3,804。"
        " [几何覆盖](geometry_coverage.csv) · [光学覆盖](optical_coverage.csv) · [核验与选样统计](geometry_selection.json)", "",
        "| 方案 | 最短 / P05 / 中位数 / P95 沿程间距（μm） | 两角 ≤25° 的沿程相邻对 |",
        "|---|---|---:|",
        "| G4 | 105.673 / 278.658 / 6645.714 / 70387.057 | 79 |",
        "| 变半径 | 52.050 / 301.356 / 6751.329 / 57850.621 | 46 |", "",
        "G4 最短相邻对为路线 117 的 72→73，间距 105.673 μm，角度 40.198° / 51.620°。"
        "变半径方案最短为 52.050 μm。首批选择真实间隔最短的已知双浅角候选 341→342，并保留中远距离、"
        "不同曲率和支路转向的真实配对。三线簇 417/432/435 中的第三个交叉 347 单独通过实际支路裁剪纳入；"
        "局部双交叉的裁剪窗经验证仅保留 341 和 342。几何筛选的 7 μm 和 14 μm 距离沿用 J 的中心线定义。", "",
        "## 冻结条件与对照", "",
        "使用 RSoft 2020.03 三维标量 BeamPROP，1310 nm，7 × 7 μm 阶跃芯区，芯层 1.5065、包层 1.5000。"
        "路线保留原生平面线段和圆弧，最小半径 15 mm。50 μm 是冻结层距和几何占用宽度。"
        "数值试件材料吸收为零，路由预算按名义 0.05 dB/cm 单独计入。输入与主路起点切向对齐。"
        "J 的 581 事件中，入射切向对齐将历史基模配对差从 −0.44422 dB 改为约 −0.020 dB。"
        "端口延长又改变了剩余差值。K 因此固定组内端口并执行成组复核。"
        "配组共同使用主路、窗口、计算网格和输出端口。用 `PROF_INACTIVE` 清除指定支路介质。"
        "转角波导的坐标宽度按端点切向修正。输出监测为主路倾角适配的同偏振投影 m0–m2，另保留计算域总功率。"
        "原生监测采样请求 2 μm，边界 BC_STBC，标量模型未启用 FullWAVE PML。"
        "基线横向网格 0.175 μm，传播步长 0.35 μm，Padé 阶 (2,2)。各试件的窗口、端点、材料、网格、原生命令、求解器哈希与实际警告均存于原生试件目录。"
        "求解日志存在 RSoft 的三维 Padé 适用性提示，等级按实测敏感度与求解器适用域判定。 [定义与数值方法](K_METHODS.md) · [原生端点索引](native_endpoints.csv)", "",
        "各端口读数先除以原生发射计算域总功率，再除以同组去支路参考 R0 的同口径端点值。"
        "两个单交叉的线性透射倍率相乘给出独立预测。下表的联合残差为联合插损减独立插损。"
        "主路 m0–m2 投影和只覆盖跟踪的三个同偏振标量模。计算域总功率可含支路场和未投影场，作为 D 级诊断输出。", "",
        "## K1 双交叉", "",
        "| 主路系列 | 设置 | 事件顺序 | 间距（μm） | 独立透射 | 联合透射 | 基模残差（dB） | 等级 | 状态 |",
        "|---|---|---|---:|---:|---:|---:|:---:|---|",
    ]
    for row in ends:
        if (row["family"] in ("pair417","pair623","pair974","pair743","pairV148")
            and row["metric"]=="receiver_m0" and row["joint_case"]=="AB" and row["launch_mode"]=="0"):
            text.append(comparison_row(row))
    text += [
        "", f"路线 417 成组的可用设置为 {', '.join(tested) or '暂无'}。基线的已观察最大敏感度为 "
        f"{number(base_sens.get('observed_sensitivity_db'),6)} dB。"
        "pilot 同时调整网格、步长、窗与短端口。fine 仅细化横向网格至 0.125 μm。"
        "ports 同时增加主路引线及支路截断裕量。lead_only 保持支路截断并增加主路引线。"
        "新输入位置的切向定义随引线重建，原生几何与笛卡尔网格夹角也随之改变。"
        "window 增大横向边界裕量，step 将传播步长减至 0.175 μm。"
        "以距离末端 6–12 μm 区间作局部读出复核，并保留末点读数。J 的同项目相对指标 0.005 dB 用于对照这些变化量。"
        "所列跨度量化已测试设置下的敏感度。 [成组数值敏感度](numerical_sensitivity.csv)", "",
        ("6.714 mm 配对的基线细化方案达到 K 前瞻计算量上限，保留已运行的粗网格结果。"
         "预检原因和窗口记录在原生清单中。 [原生端点索引](native_endpoints.csv)"
         if cases.get("pair743_base_fwd_m0",{}).get("status")=="geometry_withheld" else ""), "",
        "| 路线 417 基线口径 | R0 | A | B | AB | 联合残差（dB） | 等级 |",
        "|---|---:|---:|---:|---:|---:|:---:|",
    ]
    for row in anchor:
        if row["variant"]=="base" and row["metric"]!="emitted_mode":
            text.append("| " + " | ".join((row["metric"], *(number(row["q_"+v]) for v in ("r0","a","b","joint")),
                         number(row["delta_il_db"],signed=True),row["evidence"])) + " |")
    text += ["", "逆向组沿同一路线重新建立输入切向，并按 342→341 排列支路。方向与顺序共同变化。"
             "正向三个标量输入模的联合端点读数如下。弱参考模式的倍率留空，个别高阶模原生弱投影仅用于条件诊断。"
             " [原生模式列](power_columns.csv)", "",
             "| 发射模 | 发射面同模投影 | 联合端点 m0 | 联合端点 m1 | 联合端点 m2 |",
             "|---|---:|---:|---:|---:|"]
    for m,r in mode_columns:
        text.append("| " + " | ".join((f"m{m}",*[raw_number(r.get(k)) for k in (
                    f"initial_m{m}","endpoint_m0","endpoint_m1","endpoint_m2")]))+" |")
    text += ["", "## K2 多交叉结构", "",
             "| 结构 | 实际候选 | 数值状态与适用范围 |", "|---|---|---|",
             f"| 连续三个交叉 | G4 623，652→653→656，744.714 / 658.948 μm | "
             f"{'已完成同参考三连与单交叉对照，见下表' if ('triple623','ABC','A;B;C') in k2_complete else '已核验几何，完整对照缺失'} |",
             "| 同一邻线反复交叉 | G4 448/217 的 124→125 为最近相邻重复边，8865.848 μm；"
             "最短双浅角重复为 120/32 的 177→176，16404.073 μm | E，需双向/同邻线内部连接和可隔离单事件控制 |",
             f"| 三线局部交叉簇 | G4 417/432/435，341、342、347 | "
             f"{'已计算保留第三边的三线簇，见下表' if ('cluster417','AB','A;B') in k2_complete else '三线几何已核验，联合结果缺失'} |",
             "| 多根波导在近距离连续交叉 | 路线 623 与 415、418、421 在 1.404 mm 内形成三个交叉；G4 495 的四次 90° 交叉三段各 250 μm | 路线 623 见三连对照；四次 90° 的高密样本为 E，待全波联合窗 |",
             "| 交叉后接圆弧 | G4 535，679 后 539.908 μm 进入圆弧 | "
             + ("已在共同参考中纳入后续首 150 μm 原生圆弧，端点见下表"
                if arc_rows[0]["grade"]!="E" else "有已核验几何和复跑 deck，联合数值缺失") + " |",
             "| 交叉后接升降 | G4 947，558 后 492.679 μm 入升降，交角 40.253°；浅角几何例 G4 672 的 710 | E，需真实三维切向接续及去支路对照 |",
             "", "| 主路系列 | 设置与对照 | 事件顺序 | 间距（μm） | 独立透射 | 联合透射 | 基模残差（dB） | 等级 | 状态 |",
             "|---|---|---|---:|---:|---:|---:|:---:|---|"]
    for row in ends:
        if (row["family"] in ("triple623","cluster417") and row["metric"]=="receiver_m0"
            and (row["delta_il_db"] or row["control_cases"]=="A;B;C")):
            text.append(comparison_row(row))
    text += ["", "三连的 ABC 对 A/B/C 与 ABC 对 AB/C 是两个独立对照。三线簇 AB 的第三边随两支路同时启用，"
             "其残差纳入第三条物理交互。三线簇与局部双交叉使用各自共同参考和窗口。"
             "跨窗口直接相减会同时包含监测面和端口差异。", "",
             "| 679 后接圆弧 | 端点 z（μm） | m0 插损（dB） | 跟踪模态和插损（dB） |",
             "|---|---:|---:|---:|"]
    for region in ("before_arc","after_150um_native_arc"):
        local={x["metric"]:x for x in arc_rows if x["region"]==region}
        text.append(f"| {region} | {number(local['m0']['z_um'],3)} | "
                    f"{number(local['m0']['excess_il_db'])} | {number(local['tracked_sum']['excess_il_db'])} |")
    text += ["", "该配对的参考保留同一圆弧。两次截面的结果给出沿程投影变化，变化中可含场的传播与模态拍频。"
             " [圆弧配对线性功率](post_crossing_arc.csv)", "",
             "## K3 级联验证与证据等级", "",
             f"非相干中间截面试算状态为 **{casc['status']}**，证据等级 {casc['evidence_grade']}。"
             "路线 417 的两事件间采用同一原生站位与切向，使用第一段主路输出列和第二段各输入模的独立计算，"
             "构建跟踪模式的单向功率级联，并用同样拆分的去支路矩阵归一。"
             "结果需连同发射模纯度、输出截面投影、截断余量、直接联合值及分母状态阅读。"
             "局部矩阵仅覆盖主路三个同偏振标量模式，支路、反射、辐射再耦合及跨算例相位需另行校准。"
             " [拆分矩阵、预测与直接值](incoherent_screen.json)", ""]
    if casc["primary"]:
        text += ["| 路线 417 级联口径 | 分段预测透射 | 整体直接透射 | 联合减预测插损（dB） |",
                 "|---|---:|---:|---:|"]
        for name,label in (("m0","m0"),("tracked_sum_m0_m2","m0–m2 投影和")):
            r=casc["primary"]["final_comparison"][name]
            text.append(f"| {label} | {number(r['normalized_prediction'])} | {number(r['normalized_joint'])} | "
                        f"{number(r['joint_minus_prediction_db'],signed=True)} |")
        mid={x["job"]:x["endpoint"] for x in casc["ordered_native_inputs"]}
        a=mid["splitA417_base_fwd_m0_A"]
        a0=mid["splitA417_base_fwd_m0_R0"]
        b=casc["primary"]["B_matrix_out_row_input_column"]
        b0=casc["primary"]["B0_matrix_out_row_input_column"]
        text += ["", "在路线 417 基线对照中，三模非相干预测的残差大于单标量乘积的残差。"
                 "第一交叉后中间截面的 m1 原生投影由去支路参考的 "
                 f"{a0['modal_power'][1]:.3e} 变为 {a['modal_power'][1]:.3e}。"
                 f"第二段 m1 输入到 m0 输出的条件线性系数为 {b[0][1]:.5f}，去支路参考为 {b0[0][1]:.5f}。"
                 f"第一段交叉算例的计算域总功率减跟踪投影和为 {a['window_total_minus_tracked']:.5f}。"
                 "这些值表征可比较的模式转换和未跟踪成分。分段独立发射、截断部分和传播窗口仍可能引入差异。"]
    text += [
             "相干级联和方向绝对串扰为 E。原生横截面复场以 `out.fld` 保存，跨算例共同参考相位、"
             "双向端口模态功率和支路绝对功率未完成校准。串扰加和误差和相干级联误差留空。"
             "m0–m2 投影的变化提示高阶模转换或再耦合可能影响基模预算。进一步的因果归因需要相位和端口的独立对照。", "",
             "A 代表达到数值验收，B 代表工程候选，C 代表有独立依据的严格上界，D 代表条件分辨或数值包络，E 代表缺少有效数据。"
             "K 保留 B/D/E。正式库中没有本项新增条目。 [直接对照数据](joint_comparison.csv) · [原生核验](K_verification.json)", "",
             "## 调度、资源与复跑", "",
             f"原生队列记录 {len(good)} 个完成或缓存命中作业，状态计数为 "
             + "、".join(f"{k} {v}" for k,v in sorted(counts.items())) + "。最大派发并发为 "
             f"{queue['peak_dispatched']}。计算按 1→2 渐增，单批共用 Phase 5 队列锁。"
             "每个尝试保存输入与版本哈希、原生输出日志、完整性校验、资源增长和单例检查点。"
             "原生运行使用 CPU BeamPROP。两个原生进程曾同时完成计算。许可证状况按原生日志的可运行记录描述。", "",
             f"{resources['samples']} 条进程采样中，整机 CPU 最低/中位/最高为 "
             f"{resources['cpu_min']:.1f}% / {resources['cpu_median']:.1f}% / {resources['cpu_max']:.1f}%，"
             f"达到 80% 的采样数 {resources['samples_at_or_above_80']}。最低可用内存 "
             f"{resources['minimum_memory_GiB']:.2f} GiB，最低可用磁盘 {resources['minimum_disk_GiB']:.2f} GiB，"
             f"单进程观测 RSS 峰值 {resources['peak_rss_MiB']:.1f} MiB。"
             "样本描述本次本机负载。两案例实际同时活跃、桌面代理与唤起查询的瞬时测量另有记录。"
             " [资源明细](native_resource_usage.csv) · [桌面与进程复核](resource_response_checks.json)", "",
             (f"同一短参考 deck 的 2 与 8 线程请求各实测一次，墙钟为 "
              f"{thread_probe['wall_seconds'][0]:.2f} 与 {thread_probe['wall_seconds'][1]:.2f} 秒，"
              f"原生监测哈希{'一致' if thread_probe['same_monitor_sha256'] else '存在差异'}。"
              "该短算例提供本机诊断，线程扩展仍受具体算例与许可条件影响。"
              if thread_probe else "桌面抽样中，两个求解进程各使用约一个逻辑核当量。"), "",
             "从 K 目录复跑，下面的命令按多个批次执行。已有通过哈希核验的相同输入会命中缓存。", "",
             "```powershell",
             "python -B -u .\\native_k.py resume pilot pairs split multiple mode_order validation additional distance --width 2",
             "python -B .\\select_k.py --check",
             "python -B .\\reduce_k.py",
             "python -B .\\cascade_k.py",
             "python -B .\\verify_k.py --write",
             "python -B .\\report_k.py",
             ".\\CHECK_STATUS.ps1",
             "```", "",
             "K2 余项复用选样清单中的真实事件 ID、冻结路线哈希和原生端口定义。"
             "同支路重复先建立保留内部邻线的联合与去支路对照，再用经复核的事件隔离方案构造单事件。"
             "四次 90° 以及短间隔陡角优先沿用 H/I 的 FullWAVE 匹配参考与方向计算口径，每次一个重算例。"
             "升降接续先保留原生三维轨迹和相同去支路参考，随后做端口匹配和加密。"
             " [H 交叉插损协议](../H_crossing_loss_convergence/CROSSING_LOSS_CONVERGENCE_REPORT.md) · "
             "[I 方向校准协议](../I_directional_crossing_crosstalk/DIRECTIONAL_CROSSING_CROSSTALK_REPORT.md) · "
             "[F 升降对照](../F_s_bend_extension/S_BEND_DATABASE_EXTENSION_REPORT.md)", "",
             "K 输出随同阶段检查点保存。L 交接仅列可继承的冻结参数与证据边界。"
             + ("" if snapshot else " [L 最小交接](L_HANDOFF.json)"), "",
    ]
    (ROOT/"MULTIPLE_CROSSING_INTERACTION_REPORT.md").write_text("\n".join(text),encoding="utf-8")
    if snapshot:
        return
    artefacts=("MULTIPLE_CROSSING_INTERACTION_REPORT.md","geometry_coverage.csv","geometry_selection.json","optical_coverage.csv",
               "joint_comparison.csv","numerical_sensitivity.csv","native_endpoints.csv","power_columns.csv",
               "incoherent_screen.json","post_crossing_arc.csv","K_verification.json")
    save(ROOT/"L_HANDOFF.json",dict(from_stage="K",target_stage="L",target_stage_started=False,utc=now(),
         source_commit="922eb87d3aa174afe2ff72b4132c88d77dbf3cf3",
         scientific_status="scoped_engineering_results_and_missing_calibrations",candidate_release_rows=0,
         nominal=dict(wavelength_um=1.31,core_um=[7,7],n_core=1.5065,n_clad=1.5,minimum_radius_mm=15,
                      layer_spacing_um=50,layout_width_um=50,alpha_db_cm=.05),
         engineering_result=dict(scope="Localized frozen routing geometry; numerical same-polarization scalar model",
               real_geometry_anchor=dict(scheme="G4",main_route=417,ordered_events=[341,342],
                                         center_spacing_um=402.709911585049),
               base_m0_joint_minus_independent_db=float(base["delta_il_db"]) if base.get("delta_il_db") else None,
               sampled_m0_delta_range_db=[min(dB),max(dB)] if dB else None,
               interval_recommendation_um=None,directional_absolute_xt_grade="E",coherent_grade="E",
               tracked_incoherent_status=casc["status"]),
         source_geometry=dict(k_coverage="geometry_coverage.csv",j_handoff="../J_real_geometry_crossing/K_HANDOFF.json",
               phase5_geometry_inventory="../00_audit/REAL_GEOMETRY_REQUIREMENTS.csv",
               projected_crossing_and_3d_proximity_need_separate_matched_controls=True),
         l_scope="Interlayer geometry, projected crossing and neighboring coupling. Use a stage-L-only serial queue.",
         resource_summary=dict(resources,thread_comparison=thread_probe),native_queue_final_status=queue["status"],
         native_closure=verification["final_closure_before_after"],
         artifact_sha256={f:digest(ROOT/f) for f in artefacts}))
    print(json.dumps({"evidence_verified": bool(verification), "completed_or_cached":len(good),
                      "anchor_residual_db":base.get("delta_il_db"),"resource":resources},ensure_ascii=False))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--snapshot",action="store_true")
    report(parser.parse_args().snapshot)

