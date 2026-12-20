"""Generate a stand-alone PDF. All tables and embedded figure pages are derived
from the independent release. Preview files are kept out of the release."""
from report_common import *
from report_cross import title_page,port_page,angle_page,mesh_page
from report_near import spacing_page,near_page,real_page,background_page
from report_board import g4_page,evidence_page,pressure_page,trade_page
def checks_page(p,d):
    p.page('数据与方法附录','结果追溯与证据边界','release_info  /  source_info  /  file_receipts  /  native_receipts  /  board_numeric_audit',
       f'本版数据日期为 {d.meta().created[:10]}。数据源为项目内 RSoft_2026_GPU_COMPLETE_OPTICAL_VALIDATION_1024、既有几何与本征模，以及本轮针对关键缺口的配对复核。原发布目录和历史验收脚本保持原状。')
    p.section('从原始资料到本版结论')
    a=d.one('parent_audit');h=d.t('cross_audit');b=d.t('board_numeric_audit')
    s=d.t('native_receipts')
    r=s.groupby('solver').size().to_dict()
    c=d.t('cross_experiments');N=d.q('SELECT count(*) n FROM file_receipts').iloc[0].n
    p.para(f'先核对 OpticalDB v4.0 的发布指纹与 {int(a.boards)} 个矩阵文件。旧快照中 {int(a.prior_branch_rows)} 条侧臂截面记录全部与现有主数据对应，最新主数据为 {int(a.current_branch_rows)} 条。另保留四分域数据。对 {len(c[c.origin=="legacy"])//2} 组历史有源和空白复场重新投影，其余入选工况按原始功率重新归一化。')
    p.para(f'新增成功求解共 {len(s)} 个。其中 FullWAVE {r.get("FullWAVE",0)} 个，均有 2026 版 GPU 日志。BeamPROP {r.get("BeamPROP",0)} 个，FemSIM {r.get("FemSIM",0)} 个。有源和空白分别计数。同一物理角度的孔径裁剪只算后处理。')
    fail=d.q("SELECT count(*) n FROM sqlite_master WHERE type='table' AND name='native_failed_attempts'").iloc[0].n
    if fail and len(d.t('native_failed_attempts')):
        p.note('367→196 的加宽窗口首次计算出现 OpenMP 线程组警告，长时间停在稀疏矩阵分解阶段。已保存中止记录，解除该求解器的线程组硬限制后按相同输入重算。只采用成功输出。')
    p.section('怎样读数据库与掩码')
    rows=[
        ['原生交叉','cross_results','center_db 是读数，qualified 选择绝对值。'],
        ['真实近邻','near_routes','对应的有效性列按方向、模型分别给出。'],
        ['整板统计','board_summary','由 board 和 method 共同定位统计口径。'],
        ['矩阵与掩码','board_masks','power 与 valid_for_scope 同行配对。'],
        ['绝对值证据','evidence_candidates','reasons 记录每条未满足的验收条件。'],
        ['逐端差值','check_o2_changes','可查受端变化与反向平行对的影响。'],
        ['原始指纹','file_receipts','保留路径、字节数和 SHA-256。']]
    p.table(['内容','表名','使用方式'],rows,[79,144,259],'lll',n=9.2,rowh=21.1)
    p.para('每块板的 NPZ 使用 1 至 1024 的通道编号，数组下标从 0 开始。功率矩阵保存线性比值。读取某项时须同时应用对应掩码。非对角缺失项在 SQLite 中保留 NULL，数组缺失值为 NaN。诊断数组可能保留未通过初筛的有限值。')
    p.section('独立验收与数值复核')
    p.para(f'先按证据对每个方向单独验收，完整的板级统计要求每个接收端都有 1023 个合格来源。代码以独立的合格、缺项、错端口样例验证放行逻辑。历史报表的固定空值和有效数量断言未参与本版判定。')
    p.para(f'对 11 份矩阵的压力情景及两种弧长参数的历史汇总，独立回算了 {int(b.n.sum())} 个数值，最大偏差为 {b.max_diff_db.max():.2e} dB。此项仅核对求和方向和统计实现。数据库内有 {int(N):,} 条文件凭据。运行 reproduce.py 可重建 CSV、7 张矢量图和报告。',gap=0)
def build(d,preview=False):
    dest=CACHE/'preview_report.pdf' if preview else REPORT
    p=Report(dest,CACHE/'preview_figures' if preview else FIG,created=d.meta().created)
    for fn in (title_page,port_page,angle_page,mesh_page,spacing_page,near_page,real_page,background_page,g4_page,evidence_page,pressure_page,trade_page,checks_page):
        fn(p,d)
    msgs=p.finish()
    if not preview:require(not msgs,'fix print layout checks')
    print(dest.name,dest.stat().st_size,flush=True)
    return dest
if __name__=='__main__':build(*arguments())
