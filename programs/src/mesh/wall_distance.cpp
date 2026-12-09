// ============================================================================
// ① 役割 (Role):
//    rans::WallDistance の実装。壁パッチの面中心だけから、全セル中心の最近傍壁面距離を
//    1 本の経路で計算し、壁を持たない領域のセルを未定義として立てる。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - WallDistance::compute(mesh): 壁面集合 → 面ごとの接平面と曲率 fit → セルごとに
//      最近傍 k 面のうち最小の正値 d を採用。d = max(t - (a U^2 + b U V + c V^2), L - R_f)
//      t = (x_c - x_f).m, U = (x_c - x_f).t1, V = (x_c - x_f).t2, m = -n_f(内法線)
//      L = |(x_c - x_f) - t m|(接平面内の横距離), R_f = 面実寸(FaceGeom::face_radius)。
//      t - q > 0(候補平面の前側)の面に限り、横範囲(L > R_f)外では d を (L - R_f) まで
//      引き上げる: 接平面外挿を面の実寸までに限定し、遠方で d → 0 になるのを防ぐ
//      (SA 破壊項 ∝ 1/d²・SST F1 が遠方で暴れる)。背面(t - q <= 0)の面は従来どおり落す。
//    - WallDistanceField::at() / check_all_defined() / check_finite_positive()
//    探索は面中心の k-d ツリー(k 最近傍)。同距離の並び順は面 index で固定し決定論的。
//    曲率 fit は周囲壁面中心の偶数次最小二乗。平面壁では係数 0 となり平面距離と一致する。
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §2(1 ファイル 1 責務)・§6.1
//    - openspec/changes/s6-turbulence-2d/tasks.md 2.1〜2.4
//    - programs/tests/criteria/turbulence_2d.toml [thresholds.wall_distance]
// ============================================================================
#include "rans/mesh/wall_distance.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <sstream>
#include <string>
#include <utility>

namespace rans {
namespace {

// 曲面 fit に使う近傍壁面の数(自身を除く)と、同一局部面とみなす法線の類似基準。
// kFitNormalDot を超えない面 = 向きが急に変わる面(直墙角の相手側壁・折り返し面)は
// stencil から落とす。混ぜると L 字形状に二次曲面を当ててしまい、角の近傍だけ
// 数 % 壊れた距離になる(実測で確認)。落とせば角の両側がそれぞれ平面として厳密解になる。
constexpr int kFitNeighbors = 6;      // 接する面を左右 3 面ずつ。広くすると円に二次面を
                                    // あてたときの 4 次項汚染で曲率が過大になる(実測:
                                    // Δθ=11.25 度で 12 面 stencil は 1/(2R) より +15 %)。
constexpr double kFitNormalDot = 0.7;    // 約 45 度。角(90 度)は除外、円筒の隣接面は残る
constexpr int kFitSearchFactor = 6;      // フィルタ後に取り残されないための過剰収集倍率

struct WallFaceLocal {
  long long face_id = -1;  // mesh.faces の添字
  double x[3]{};           // 面中心
  double m[3]{};           // 内法線 = -n(流体側を向く単位ベクトル)
  double t1[3]{};          // 接平面の正規直交基底
  double t2[3]{};
  double radius = 0.0;  // 面の実寸(max |vertex - centroid|)。接平面外挿の横範囲
  double a = 0.0;  // 曲面 z = a u^2 + b u v + c v^2 の係数(平面壁では 0)
  double b = 0.0;
  double c = 0.0;
};

double dot3(const double p[3], const double q[3]) {
  return p[0] * q[0] + p[1] * q[1] + p[2] * q[2];
}

void cross3(const double p[3], const double q[3], double out[3]) {
  out[0] = p[1] * q[2] - p[2] * q[1];
  out[1] = p[2] * q[0] - p[0] * q[2];
  out[2] = p[0] * q[1] - p[1] * q[0];
}

// 法線 n に直交する基底 (t1, t2) を決定的に作る。n と最も直交する座標軸を種にする。
void build_tangent_frame(const double n[3], double t1[3], double t2[3]) {
  const double abs0 = std::abs(n[0]);
  const double abs1 = std::abs(n[1]);
  const double abs2 = std::abs(n[2]);
  double ref[3] = {0.0, 0.0, 0.0};
  if (abs0 <= abs1 && abs0 <= abs2) {
    ref[0] = 1.0;
  } else if (abs1 <= abs2) {
    ref[1] = 1.0;
  } else {
    ref[2] = 1.0;
  }
  const double projection = dot3(ref, n);
  for (int d = 0; d < 3; ++d) t1[d] = ref[d] - projection * n[d];
  const double norm = std::sqrt(dot3(t1, t1));
  if (!(norm > 0.0) || !std::isfinite(norm)) {
    // 退化した(単位法線になっていない)面。Mesh::validate() で通常は弾かれるが、
    // 入ってきても未定義動作にしないため直交基底を一定値で立てる(距離は NaN 除外で未定義扱い)。
    t1[0] = 1.0;
    t1[1] = 0.0;
    t1[2] = 0.0;
    t2[0] = 0.0;
    t2[1] = 1.0;
    t2[2] = 0.0;
    return;
  }
  for (int d = 0; d < 3; ++d) t1[d] /= norm;
  cross3(n, t1, t2);
}

// 壁面中心の点集合に対する k-d ツリー。壁面ベクトルの vector を外部から借用し、
// 返り値は外部 vector の添字(連番)を返すので呼び出し側は walls[.] を直接引ける。
// 同一距離の並べ替えは連番固定なので、格子が同じなら検索結果も再現する。
class FaceKdTree {
 public:
  explicit FaceKdTree(const std::vector<WallFaceLocal>& faces) : faces_(&faces) {
    ids_.resize(faces.size());
    for (std::size_t i = 0; i < ids_.size(); ++i) ids_[i] = static_cast<long long>(i);
    left_.assign(ids_.size(), -1);
    right_.assign(ids_.size(), -1);
    axis_.assign(ids_.size(), 0);
    if (!ids_.empty()) root_ = build(0, static_cast<long long>(ids_.size()), 0);
  }

  // 点 p に近い順に最大 k 件の (二乗距離, 壁面の連番)。壁面が 1 件もないときは空。
  std::vector<std::pair<double, long long>> nearest(const double p[3], int k) const {
    std::vector<std::pair<double, long long>> best;
    if (root_ >= 0) search(root_, p, k, best);
    return best;
  }

 private:
  long long build(long long begin, long long end, int depth) {
    if (begin >= end) return -1;
    const long long mid = begin + (end - begin) / 2;
    int axis = depth % 3;
    double spread[3] = {0.0, 0.0, 0.0};
    for (int d = 0; d < 3; ++d) {
      double lo = (*faces_)[static_cast<std::size_t>(begin)].x[d];
      double hi = lo;
      for (long long i = begin + 1; i < end; ++i) {
        const double value = (*faces_)[static_cast<std::size_t>(i)].x[d];
        lo = std::min(lo, value);
        hi = std::max(hi, value);
      }
      spread[d] = hi - lo;
    }
    if (spread[1] > spread[axis]) axis = 1;
    if (spread[2] > spread[axis]) axis = 2;
    std::nth_element(ids_.begin() + static_cast<std::ptrdiff_t>(begin),
                     ids_.begin() + static_cast<std::ptrdiff_t>(mid),
                     ids_.begin() + static_cast<std::ptrdiff_t>(end),
                     [&](long long lhs, long long rhs) {
                       const double xl = (*faces_)[static_cast<std::size_t>(lhs)].x[axis];
                       const double xr = (*faces_)[static_cast<std::size_t>(rhs)].x[axis];
                       if (xl != xr) return xl < xr;
                       return lhs < rhs;
                     });
    axis_[static_cast<std::size_t>(mid)] = axis;
    left_[static_cast<std::size_t>(mid)] = build(begin, mid, depth + 1);
    right_[static_cast<std::size_t>(mid)] = build(mid + 1, end, depth + 1);
    return mid;
  }

  void search(long long node, const double p[3], int k,
              std::vector<std::pair<double, long long>>& best) const {
    if (node < 0) return;
    const long long slot = ids_[static_cast<std::size_t>(node)];
    const WallFaceLocal& f = faces_->at(static_cast<std::size_t>(slot));
    const double delta[3] = {p[0] - f.x[0], p[1] - f.x[1], p[2] - f.x[2]};
    const double dist2 = dot3(delta, delta);
    const bool accepted = static_cast<int>(best.size()) < k || dist2 < best.back().first ||
                          (dist2 == best.back().first && slot < best.back().second);
    if (accepted) {
      best.emplace_back(dist2, slot);
      std::sort(best.begin(), best.end(), [](const auto& lhs, const auto& rhs) {
        if (lhs.first != rhs.first) return lhs.first < rhs.first;
        return lhs.second < rhs.second;
      });
      if (static_cast<int>(best.size()) > k) best.pop_back();
    }
    const int axis = axis_[static_cast<std::size_t>(node)];
    const double diff = p[axis] - f.x[axis];
    const long long left = left_[static_cast<std::size_t>(node)];
    const long long right = right_[static_cast<std::size_t>(node)];
    const long long near_child = diff < 0.0 ? left : right;
    const long long far_child = diff < 0.0 ? right : left;
    search(near_child, p, k, best);
    if (static_cast<int>(best.size()) < k || diff * diff < best.back().first) {
      search(far_child, p, k, best);
    }
  }

  const std::vector<WallFaceLocal>* faces_ = nullptr;
  std::vector<long long> ids_;
  std::vector<long long> left_;
  std::vector<long long> right_;
  std::vector<int> axis_;
  long long root_ = -1;
};

// 偶数次曲面 z = a u^2 + b u v + c v^2 の係数。3 つまとめて渡す(個々の double* は
// 取り違えやすいので 1 構造体にする)。
struct QuadCoeff {
  double a = 0.0;
  double b = 0.0;
  double c = 0.0;
};

// 周囲壁面中心から偶数次曲面 z = a u^2 + b u v + c v^2 を最小二乗 fit する。
// 対角が極小の項 = その方向の曲率が観測できない項(2D 使用時の厚み方向など)は落として解く。
// 未知数は高々 3 なので 3x4 の固定配列でガウスの消去法を回す(動的確保と添字計算を置かない)。
// 解けない場合は false を返し、呼び出し側は平面仮定 (a = b = c = 0) へ落ちる。
bool fit_even_quadratic(const std::vector<std::array<double, 3>>& uvz, QuadCoeff* out) {
  double ata[3][3] = {};
  double atz[3] = {};
  for (const auto& e : uvz) {
    const double phi[3] = {e[0] * e[0], e[0] * e[1], e[1] * e[1]};
    for (int i = 0; i < 3; ++i) {
      for (int j = 0; j < 3; ++j) ata[i][j] += phi[i] * phi[j];
      atz[i] += phi[i] * e[2];
    }
  }
  double diag_max = 0.0;
  for (int i = 0; i < 3; ++i) diag_max = std::max(diag_max, std::abs(ata[i][i]));
  if (!(diag_max > 0.0) || !std::isfinite(diag_max)) return false;
  int keep[3] = {0, 0, 0};
  int n = 0;
  for (int i = 0; i < 3; ++i) {
    if (std::abs(ata[i][i]) > 1.0e-9 * diag_max) keep[n++] = i;
  }
  if (n == 0) return false;
  double aug[3][4] = {};
  for (int i = 0; i < n; ++i) {
    for (int j = 0; j < n; ++j) aug[i][j] = ata[keep[i]][keep[j]];
    aug[i][n] = atz[keep[i]];
  }
  for (int col = 0; col < n; ++col) {
    int row_pivot = col;
    double magnitude = std::abs(aug[col][col]);
    for (int r = col + 1; r < n; ++r) {
      const double candidate = std::abs(aug[r][col]);
      if (candidate > magnitude) {
        magnitude = candidate;
        row_pivot = r;
      }
    }
    if (!(magnitude > 1.0e-14 * diag_max)) return false;
    if (row_pivot != col) {
      for (int j = 0; j <= n; ++j) std::swap(aug[col][j], aug[row_pivot][j]);
    }
    for (int r = 0; r < n; ++r) {
      if (r == col) continue;
      const double factor = aug[r][col] / aug[col][col];
      for (int j = col; j <= n; ++j) aug[r][j] -= factor * aug[col][j];
    }
  }
  double sol[3] = {0.0, 0.0, 0.0};
  for (int i = 0; i < n; ++i) {
    const double value = aug[i][n] / aug[i][i];
    if (!std::isfinite(value)) return false;
    sol[keep[i]] = value;
  }
  out->a = sol[0];
  out->b = sol[1];
  out->c = sol[2];
  return true;
}

// spec の patch 名に対応する境界面 index を集める。未知名は BC 設定の誤りとして例外。
std::vector<long long> collect_wall_faces(const Mesh& mesh, const WallDistanceSpec& spec) {
  std::vector<long long> face_ids;
  for (const std::string& name : spec.wall_patch_names) {
    const BoundaryPatch* patch = mesh.find_patch(name);
    if (patch == nullptr) {
      throw SolverError(ErrCode::InvalidBc, "wall distance: unknown patch name", name);
    }
    for (const long long face_id : patch->face_ids) {
      if (face_id < 0 || face_id >= static_cast<long long>(mesh.faces.size())) {
        throw SolverError(ErrCode::InvalidMesh, "wall distance: face id out of range", name);
      }
      face_ids.push_back(face_id);
    }
  }
  std::sort(face_ids.begin(), face_ids.end());
  face_ids.erase(std::unique(face_ids.begin(), face_ids.end()), face_ids.end());
  for (const long long face_id : face_ids) {
    if (mesh.faces[static_cast<std::size_t>(face_id)].neighbour >= 0) {
      throw SolverError(ErrCode::InvalidMesh, "wall distance: patch face must be a boundary face");
    }
  }
  return face_ids;
}

// 壁面の曲率係数を埋める(w.x / w.m / w.t1 / w.t2 は呼び出し側で作成済み)。
// tree は w.x を照会するだけなので walls の連番と一致する。平面化へ落とした件数を返す。
long long fit_wall_curvature(const FaceKdTree& tree, std::vector<WallFaceLocal>* walls) {
  long long n_fallback = 0;
  std::vector<std::array<double, 3>> uvz;
  uvz.reserve(static_cast<std::size_t>(kFitNeighbors));
  for (std::size_t i = 0; i < walls->size(); ++i) {
    WallFaceLocal& w = walls->at(i);
    uvz.clear();
    const std::vector<std::pair<double, long long>> candidates =
        tree.nearest(w.x, kFitNeighbors * kFitSearchFactor);
    for (const auto& candidate : candidates) {
      if (static_cast<int>(uvz.size()) >= kFitNeighbors) break;
      const long long j = candidate.second;
      if (static_cast<std::size_t>(j) == i) continue;  // 自身は除外
      const WallFaceLocal& other = walls->at(static_cast<std::size_t>(j));
      if (dot3(other.m, w.m) <= kFitNormalDot) continue;  // 局部面が続かない壁面は使わない
      const double delta[3] = {other.x[0] - w.x[0], other.x[1] - w.x[1], other.x[2] - w.x[2]};
      uvz.push_back({dot3(delta, w.t1), dot3(delta, w.t2), dot3(delta, w.m)});
    }
    QuadCoeff coeff;
    if (static_cast<int>(uvz.size()) < 3 || !fit_even_quadratic(uvz, &coeff)) {
      // 近傍が足りない／連成が解けない壁面は平面仮定へ落とす(件数は統計として記録)。
      w.a = 0.0;
      w.b = 0.0;
      w.c = 0.0;
      ++n_fallback;
    } else {
      w.a = coeff.a;
      w.b = coeff.b;
      w.c = coeff.c;
    }
  }
  return n_fallback;
}

}  // namespace

bool WallDistanceField::is_defined(long long cell) const {
  if (cell < 0 || cell >= n_cells) {
    throw SolverError(ErrCode::CountMismatch, "wall distance: cell index out of range",
                      std::to_string(cell));
  }
  return defined[static_cast<std::size_t>(cell)] != 0;
}

double WallDistanceField::at(long long cell) const {
  if (!is_defined(cell)) {
    throw SolverError(ErrCode::InvalidParameter,
                      "wall distance requested for undefined cell (no wall in mesh?)",
                      std::to_string(cell));
  }
  return distance[static_cast<std::size_t>(cell)];
}

void WallDistanceField::check_all_defined(std::string_view context) const {
  if (n_undefined != 0) {
    std::ostringstream os;
    os << "wall distance: " << n_undefined << " of " << n_cells
       << " cells have no defined wall distance";
    throw SolverError(ErrCode::InvalidParameter, os.str(), std::string(context));
  }
}

void WallDistanceField::check_finite_positive(std::string_view context) const {
  for (long long c = 0; c < n_cells; ++c) {
    const std::size_t i = static_cast<std::size_t>(c);
    if (defined[i] == 0) continue;
    const double value = distance[i];
    if (!(value > 0.0) || !std::isfinite(value)) {
      std::ostringstream os;
      os << "wall distance: non-positive or non-finite value " << value;
      throw SolverError(ErrCode::NonFiniteState, os.str(),
                        std::string(context) + " cell=" + std::to_string(c));
    }
  }
}

WallDistance::WallDistance(WallDistanceSpec spec) : spec_(std::move(spec)) {
  if (spec_.n_candidate_faces < 1) {
    throw SolverError(ErrCode::InvalidParameter, "wall distance: n_candidate_faces must be >= 1",
                      std::to_string(spec_.n_candidate_faces));
  }
}

const WallDistanceField& WallDistance::compute(const Mesh& mesh) {
  std::ostringstream key;
  key << static_cast<const void*>(&mesh) << '|' << mesh.n_cells << '|'
      << spec_.n_candidate_faces;
  std::vector<std::string> names = spec_.wall_patch_names;
  std::sort(names.begin(), names.end());
  names.erase(std::unique(names.begin(), names.end()), names.end());
  for (const std::string& name : names) key << '|' << name;
  const std::string cache_key = key.str();
  if (cache_key == cache_key_) return field_;  // 再計算タイミングの固定(task 2.4)

  ++compute_calls_;
  cache_key_ = cache_key;

  WallDistanceField field;
  field.n_cells = mesh.n_cells;
  field.distance.assign(static_cast<std::size_t>(mesh.n_cells), kWallDistanceUndefined);
  field.defined.assign(static_cast<std::size_t>(mesh.n_cells), 0);
  field.n_undefined = mesh.n_cells;

  WallDistanceSpec effective = spec_;
  effective.wall_patch_names = names;
  const std::vector<long long> face_ids = collect_wall_faces(mesh, effective);
  if (face_ids.empty()) {
    field_ = std::move(field);  // 壁パッチ指定なし = 全セル未定義(エラーにしない)
    return field_;
  }

  // (1) 壁面ごとの内法線と接平面
  // 2D 押し出し格子（全壁面中心の z 座標が同一）では face_radius が押し出し厚み Δz/2 を
  // 含んで面幅 Δs/2 より桁違いに大きくなり、隣接曲面の 2 次外挿が他セルへ漏れて d が潰れる。
  // 全壁面中心の z 広がりが実質ゼロのときは、メッシュ全体の z 厚み Δz = z_all_max - z_all_min
  // から面内半幅 Δs/2 = area / (2·Δz) を厳密復元して横到達半径に使う（Δs < Δz でも Δs > Δz でも厳密）。
  double z_min = std::numeric_limits<double>::infinity();
  double z_max = -std::numeric_limits<double>::infinity();
  for (long long fid : face_ids) {
    const double z = mesh.faces[static_cast<std::size_t>(fid)].centroid[2];
    z_min = std::min(z_min, z);
    z_max = std::max(z_max, z);
  }
  const bool extruded_2d_z = (z_max - z_min) <= 1e-12;
  double z_mesh_span = 0.0;
  if (extruded_2d_z && !mesh.faces.empty()) {
    double za_min = std::numeric_limits<double>::infinity();
    double za_max = -std::numeric_limits<double>::infinity();
    for (const FaceGeom& f : mesh.faces) {
      za_min = std::min(za_min, f.centroid[2]);
      za_max = std::max(za_max, f.centroid[2]);
    }
    z_mesh_span = za_max - za_min;
  }

  std::vector<WallFaceLocal> walls(face_ids.size());
  for (std::size_t i = 0; i < face_ids.size(); ++i) {
    const FaceGeom& f = mesh.faces[static_cast<std::size_t>(face_ids[i])];
    WallFaceLocal& w = walls[i];
    w.face_id = face_ids[i];
    for (int d = 0; d < 3; ++d) {
      w.x[d] = f.centroid[d];
      w.m[d] = -f.normal[d];  // 壁の外向き法線の反向 = 流体側
    }
    double eff_radius = f.face_radius;
    if (extruded_2d_z && z_mesh_span > 1e-12 && f.face_radius > 0.0 && f.area > 0.0) {
      const double inplane_half = 0.5 * f.area / z_mesh_span;
      if (inplane_half > 0.0 && inplane_half < eff_radius) {
        eff_radius = inplane_half;
      }
    }
    w.radius = eff_radius;  // 接平面外挿を限定する面実寸(0 = 面中心距離へフォールバック)
    build_tangent_frame(w.m, w.t1, w.t2);
  }

  // (2) 面中心の k-d ツリー → (3) 曲率係数の fit
  const FaceKdTree tree(walls);
  field.n_wall_faces = static_cast<long long>(walls.size());
  field.n_curvature_fit_fallback = fit_wall_curvature(tree, &walls);
  double curv_sum2 = 0.0;
  for (const WallFaceLocal& w : walls) {
    const double mean_curvature = w.a + w.c;  // フィットした z = a u² + b uv + c v² の Δz/2
    curv_sum2 += mean_curvature * mean_curvature;
  }
  field.curv_rms = std::sqrt(curv_sum2 / static_cast<double>(walls.size()));

  // (4) 全セル中心: 最近傍 k 候補から d を評価し、正値の最小値を採用する
  long long n_defined = 0;
  for (long long c = 0; c < mesh.n_cells; ++c) {
    const std::size_t ci = static_cast<std::size_t>(c);
    const double xc[3] = {mesh.cell_centroid[3 * ci], mesh.cell_centroid[3 * ci + 1],
                          mesh.cell_centroid[3 * ci + 2]};
    double best_d = 0.0;
    bool found = false;
    for (const auto& candidate : tree.nearest(xc, spec_.n_candidate_faces)) {
      const WallFaceLocal& w = walls[static_cast<std::size_t>(candidate.second)];
      const double delta[3] = {xc[0] - w.x[0], xc[1] - w.x[1], xc[2] - w.x[2]};
      const double normal_gap = dot3(delta, w.m);
      const double u = dot3(delta, w.t1);
      const double v = dot3(delta, w.t2);
      const double lateral = std::sqrt(u * u + v * v);
      // 接平面・曲面外挿を面の実寸(radius)より横へは伸ばさない。面の横範囲の外では
      // (u, v) を面半径へクランプして曲面高さを評価し、面端からの横はみ出し reach = lateral - radius
      // と合成したユークリッド距離 √(d_surf² + reach²) を使う（凹曲面での外挿潰れ・前縁上流の
      // d→0 を防止）。面上(lateral <= radius)は従来式とビット同一。
      const double reach = (lateral > w.radius) ? (lateral - w.radius) : 0.0;
      const double scale = (reach > 0.0 && lateral > 0.0) ? (w.radius / lateral) : 1.0;
      const double uc = u * scale;
      const double vc = v * scale;
      const double d_surf = normal_gap - (w.a * uc * uc + w.b * uc * vc + w.c * vc * vc);
      // 背面(d_surf <= 0)は従来どおり候補から落とす（ノズル板の裏面漏れ防止）。
      if (!(d_surf > 0.0) || !std::isfinite(d_surf)) continue;
      const double d = (reach > 0.0) ? std::hypot(d_surf, reach) : d_surf;
      if (!(d > 0.0) || !std::isfinite(d)) continue;
      if (!found || d < best_d) best_d = d;
      found = true;
    }
    if (!found) continue;  // 候補がすべて不正 = このセルは未定義のまま
    field.distance[ci] = best_d;
    field.defined[ci] = 1;
    ++n_defined;
    if (n_defined == 1) {
      field.d_min = best_d;
      field.d_max = best_d;
    } else {
      field.d_min = std::min(field.d_min, best_d);
      field.d_max = std::max(field.d_max, best_d);
    }
  }
  field.n_undefined = mesh.n_cells - n_defined;

  field_ = std::move(field);
  return field_;
}

}  // namespace rans
