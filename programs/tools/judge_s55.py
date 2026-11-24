#!/usr/bin/env python3
# ============================================================================
# ① 役割 (Role):
#    S5.5 前処理強化の受入基準 C1〜C4（2026-11-21 人間承認・固定）の機械判定。
# ② 主な公開関数・数式 (Public API & Equations):
#    main(): 候補フル受入 JSON を読み、受入①〜④と C1〜C4 を表で出力。
#      C1 = ①〜④ 全格子 PASS（① ratio<=1e-8 ② bc_max<=5e-11
#           ③ e_max_cf<=l2roe 同格子+0.5pt ④ wall<=1.5×l2roe 同格子）
#      C2 = 3 格子合計 wall <= 1344.0 s（基準線 1679.5 s × 0.8 の承認値 1344）
#      C3 = 採用 restart <= 80 かつ 64×48 が 300 steps 内収束（①で内包）
#      C4 = e_max_cf が基準線と絶対差 <= 1e-3（事前宣言: 別数値経路のため
#           ビット一致は不可能。「収束解の物理的一致」として 0.1 pt を許容）
# ③ 対応する設計書セクション (Design Reference):
#    - openspec/changes/s5-5-preconditioning/proposal.md（基準 C1〜C4 の正本）
#    - docs/s5_5_preconditioning.md（実測記録・判定経緯）
# usage: judge_s55.py <candidate_full_acceptance.json> <restart> [--json out.json]
# ============================================================================
import json
import sys

L2ROE = 'results/S5/ausm/blasius_l2roe_ref.json'
BASE = 'results/S5/shus_slau/blasius_slau_r120_pol2.json'
RATIO_CAP, BC_CAP, CF_PT, WALL_F = 1e-8, 5e-11, 0.5, 1.5
C2_CAP = 1344.0
C4_TOL = 1e-3


def rows(path):
    d = json.load(open(path))
    return {(g['nx'], g['ny']): g for g in d['grids']}, d


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    path, restart = args[0], int(args[1])
    json_out = None
    if '--json' in sys.argv:
        json_out = sys.argv[sys.argv.index('--json') + 1]
    cand, _ = rows(path)
    ref, _ = rows(L2ROE)
    base, _ = rows(BASE)
    fail = []
    per_grid = []
    print(f'candidate={path} restart={restart}')
    tot_wall = 0.0
    for k in sorted(cand):
        g, r, b = cand[k], ref[k], base[k]
        bc = max(g['boundary_account'].values())
        checks = {
            '①ratio': (not g['aborted']) and g['residual_ratio'] <= RATIO_CAP,
            '②bc': bc <= BC_CAP,
            '③cf-l2roe': g['e_max_cf'] <= r['e_max_cf'] + CF_PT / 100,
            '④wall-l2roe': g['walltime'] <= WALL_F * r['walltime'],
            'C4一致': abs(g['e_max_cf'] - b['e_max_cf']) <= C4_TOL,
        }
        tot_wall += g['walltime']
        print(f"{k[0]}x{k[1]}: steps={g['steps']:3d} ratio={g['residual_ratio']:.2e}"
              f" bc={bc:.2e} cf={100*g['e_max_cf']:.4f}%(base {100*b['e_max_cf']:.4f})"
              f" wall={g['walltime']:.0f}s mv/st={g['matvecs_total']/g['steps']:.0f}"
              f" scheme={g['precond']['scheme']} ns={g['precond']['nsweeps']}")
        for tag, ok in checks.items():
            print(f'   {tag}: {"PASS" if ok else "FAIL"}')
            if not ok:
                fail.append(f'{k} {tag}')
        per_grid.append({'grid': f'{k[0]}x{k[1]}', 'steps': g['steps'],
                         'ratio': g['residual_ratio'], 'bc_max': bc,
                         'e_max_cf': g['e_max_cf'], 'wall_s': g['walltime'],
                         'checks': checks})
    # C3 は「restart<=80」だけでなく 64×48 の 300 steps 内収束（＝①）を内包する。
    ok2 = tot_wall <= C2_CAP
    ok3 = restart <= 80 and all(
        c['checks']['①ratio'] for c in per_grid if c['grid'] == '64x48')
    c3_note = ('restart<=80 かつ 64x48 が 300 steps 内収束'
               if ok3 else 'restart<=80 だが 64x48 が 300 steps 内未収束（①内包で不成立）'
               if restart <= 80 else f'restart={restart} > 80')
    print(f'C2 合計wall={tot_wall:.1f}s <= {C2_CAP}: {"PASS" if ok2 else "FAIL"}'
          + ('（未収束打ち切りの wall は参考値）'
             if any(not c['checks']['①ratio'] for c in per_grid) else ''))
    print(f'C3 restart={restart}: {"PASS" if ok3 else "FAIL"}（{c3_note}）')
    if not ok2:
        fail.append('C2')
    if not ok3:
        fail.append('C3')
    result = 'ALL_CRITERIA_PASS' if not fail else 'FAIL: ' + ', '.join(fail)
    print('RESULT:', result)
    if json_out:
        json.dump({'candidate': path, 'restart': restart, 'total_wall_s': tot_wall,
                   'c2_cap_s': C2_CAP, 'per_grid': per_grid,
                   'C2': ok2, 'C3': ok3, 'C3_note': c3_note, 'verdict': result},
                  open(json_out, 'w'), indent=1, ensure_ascii=False)
    sys.exit(0 if not fail else 1)


main()
