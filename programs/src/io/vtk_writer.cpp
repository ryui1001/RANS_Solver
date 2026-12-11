// ============================================================================
// ① 役割 (Role):
//    VTK XML UnstructuredGrid (.vtu) 形式の 3D 流れ場出力実装。
//    CGNS 原格子の節点・HEXA_8/TETRA_4 接続から体積 .vtu を出力する経路と、
//    任意 Mesh のセル中心点群 .vtu を出力する経路を提供する。
// ② 主な公開クラス・関数・数式 (Public API & Equations):
//    - write_cgns_vtu(), write_centroid_vtu()
// ③ 対応する設計書セクション (Design Reference):
//    - docs/architecture_design.md §4.1
// ============================================================================
#include "rans/io/vtk_writer.hpp"

#include <cgnslib.h>

#include <cmath>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <string>
#include <vector>

#ifndef CGN_MAX_NAMELEN
#define CGN_MAX_NAMELEN 32
#endif

namespace rans {
namespace {

struct CgGuard {
  int fn = -1;
  ~CgGuard() {
    if (fn >= 0) cg_close(fn);
  }
};

void cg_ok(int rc, const char* what, const std::string& path) {
  if (rc != CG_OK) {
    const char* err = cg_get_error();
    throw SolverError(ErrCode::InvalidMesh,
                      std::string(what) + (err ? std::string(": ") + err : ""), path);
  }
}

void write_scalar_array(std::ofstream& os, const char* name, std::span<const double> vals) {
  os << "        <DataArray type=\"Float64\" Name=\"" << name << "\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < vals.size(); ++i) {
    if (i % 8 == 0) os << "          ";
    os << vals[i] << ((i % 8 == 7 || i + 1 == vals.size()) ? '\n' : ' ');
  }
  os << "        </DataArray>\n";
}

void write_cell_data_block(std::ofstream& os, const VtuFieldInputs& in) {
  const std::size_t nc = static_cast<std::size_t>(in.mesh->n_cells);
  std::vector<double> rho(nc), p(nc), T(nc), mach(nc), cp(nc);
  std::vector<double> vel(3 * nc);
  const double inv_q = (in.q_inf > 0.0) ? (1.0 / in.q_inf) : 1.0;

  for (std::size_t c = 0; c < nc; ++c) {
    const Primitive q = in.gas->to_primitive((*in.states)[c], static_cast<long long>(c));
    rho[c] = q.rho;
    p[c] = q.p;
    T[c] = q.T;
    const double speed = std::sqrt(q.u * q.u + q.v * q.v + q.w * q.w);
    mach[c] = (q.a > 0.0) ? (speed / q.a) : 0.0;
    cp[c] = (q.p - in.p_inf) * inv_q;
    vel[3 * c + 0] = q.u;
    vel[3 * c + 1] = q.v;
    vel[3 * c + 2] = q.w;
  }

  os << "      <CellData Scalars=\"Mach\" Vectors=\"Velocity\">\n";
  write_scalar_array(os, "rho", rho);
  write_scalar_array(os, "p", p);
  write_scalar_array(os, "T", T);
  write_scalar_array(os, "Mach", mach);
  write_scalar_array(os, "Cp", cp);

  os << "        <DataArray type=\"Float64\" Name=\"Velocity\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (std::size_t c = 0; c < nc; ++c) {
    os << "          " << vel[3 * c + 0] << ' ' << vel[3 * c + 1] << ' ' << vel[3 * c + 2] << '\n';
  }
  os << "        </DataArray>\n";

  if (in.wall != nullptr && in.wall->distance.size() == nc) {
    write_scalar_array(os, "wall_dist", in.wall->distance);
  }
  if (in.mu_mol.size() == nc) {
    write_scalar_array(os, "mu_mol", in.mu_mol);
  }
  if (in.mu_t.size() == nc) {
    write_scalar_array(os, "mu_t", in.mu_t);
    if (in.mu_mol.size() == nc) {
      std::vector<double> ratio(nc, 0.0);
      for (std::size_t c = 0; c < nc; ++c) {
        ratio[c] = (in.mu_mol[c] > 0.0) ? (in.mu_t[c] / in.mu_mol[c]) : 0.0;
      }
      write_scalar_array(os, "mu_t_ratio", ratio);
    }
  }
  if (in.turb != nullptr && in.turb->n_cells() == nc) {
    for (int s = 0; s < in.turb->n_scalars(); ++s) {
      const std::string name = (in.turb->n_scalars() == 1)
                                   ? "nu_tilde"
                                   : (s == 0 ? "k" : "omega_or_lnomega");
      write_scalar_array(os, name.c_str(), in.turb->scalar(s));
    }
  }
  os << "      </CellData>\n";
}

void validate_vtu_inputs(const VtuFieldInputs& in) {
  if (!in.mesh || !in.gas || !in.states) {
    throw SolverError(ErrCode::InvalidParameter, "VtuFieldInputs missing mesh/gas/states");
  }
  if (in.states->size() != static_cast<std::size_t>(in.mesh->n_cells)) {
    throw SolverError(ErrCode::CountMismatch, "VtuFieldInputs states size mismatch");
  }
}

}  // namespace

void write_cgns_vtu(const std::string& cgns_path, const std::string& out_vtu_path,
                    const VtuFieldInputs& in) {
  validate_vtu_inputs(in);

  CgGuard cg;
  cg_ok(cg_open(cgns_path.c_str(), CG_MODE_READ, &cg.fn), "cg_open", cgns_path);
  int nzones = 0;
  cg_ok(cg_nzones(cg.fn, 1, &nzones), "cg_nzones", cgns_path);

  std::vector<double> px, py, pz;
  std::vector<std::int64_t> conn;
  std::vector<std::int64_t> offsets;
  std::vector<int> types;

  std::int64_t vbase = 0;
  for (int z = 1; z <= nzones; ++z) {
    char zname[CGN_MAX_NAMELEN + 1] = {0};
    cgsize_t zsize[9] = {0};
    cg_ok(cg_zone_read(cg.fn, 1, z, zname, zsize), "cg_zone_read", cgns_path);
    ZoneType_t ztype = ZoneTypeNull;
    cg_ok(cg_zone_type(cg.fn, 1, z, &ztype), "cg_zone_type", zname);
    if (ztype != Unstructured) {
      throw SolverError(ErrCode::InvalidMesh, "write_cgns_vtu requires Unstructured CGNS", zname);
    }
    const std::int64_t nn = zsize[0];
    const std::size_t old_n = px.size();
    px.resize(old_n + static_cast<std::size_t>(nn));
    py.resize(old_n + static_cast<std::size_t>(nn));
    pz.resize(old_n + static_cast<std::size_t>(nn));
    const cgsize_t lo3[3] = {1, 1, 1}, hi3[3] = {nn, 1, 1};
    cg_ok(cg_coord_read(cg.fn, 1, z, "CoordinateX", RealDouble, lo3, hi3, px.data() + old_n),
          "cg_coord_read X", zname);
    cg_ok(cg_coord_read(cg.fn, 1, z, "CoordinateY", RealDouble, lo3, hi3, py.data() + old_n),
          "cg_coord_read Y", zname);
    cg_ok(cg_coord_read(cg.fn, 1, z, "CoordinateZ", RealDouble, lo3, hi3, pz.data() + old_n),
          "cg_coord_read Z", zname);

    int nsec = 0;
    cg_ok(cg_nsections(cg.fn, 1, z, &nsec), "cg_nsections", zname);
    for (int s = 1; s <= nsec; ++s) {
      char sname[CGN_MAX_NAMELEN + 1] = {0};
      ElementType_t etype = ElementTypeNull;
      cgsize_t first = 0, last = 0, dsize = 0;
      int nbndry = 0, pflag = 0;
      cg_ok(cg_section_read(cg.fn, 1, z, s, sname, &etype, &first, &last, &nbndry, &pflag),
            "cg_section_read", zname);
      const char* ename = cg_ElementTypeName(etype);
      int vtk_type = 0, npe = 0;
      if (std::strcmp(ename, "HEXA_8") == 0) {
        vtk_type = 12;  // VTK_HEXAHEDRON
        npe = 8;
      } else if (std::strcmp(ename, "TETRA_4") == 0) {
        vtk_type = 10;  // VTK_TETRA
        npe = 4;
      } else {
        continue;
      }
      cg_ok(cg_ElementDataSize(cg.fn, 1, z, s, &dsize), "cg_ElementDataSize", zname);
      std::vector<cgsize_t> raw(static_cast<std::size_t>(dsize));
      cg_ok(cg_elements_read(cg.fn, 1, z, s, raw.data(), nullptr), "cg_elements_read", zname);
      const std::int64_t ne = last - first + 1;
      for (std::int64_t e = 0; e < ne; ++e) {
        for (int k = 0; k < npe; ++k) {
          conn.push_back(vbase + static_cast<std::int64_t>(raw[static_cast<std::size_t>(e * npe + k)]) - 1);
        }
        offsets.push_back(static_cast<std::int64_t>(conn.size()));
        types.push_back(vtk_type);
      }
    }
    vbase += nn;
  }

  if (static_cast<long long>(types.size()) != in.mesh->n_cells) {
    throw SolverError(ErrCode::CountMismatch,
                      "write_cgns_vtu: CGNS cell count does not match rans::Mesh::n_cells",
                      cgns_path);
  }

  std::ofstream os(out_vtu_path);
  if (!os) {
    throw SolverError(ErrCode::InvalidParameter, "cannot open output VTU file", out_vtu_path);
  }
  os << std::setprecision(10);
  os << "<?xml version=\"1.0\"?>\n"
     << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
     << "  <UnstructuredGrid>\n"
     << "    <Piece NumberOfPoints=\"" << px.size() << "\" NumberOfCells=\"" << types.size() << "\">\n"
     << "      <Points>\n"
     << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < px.size(); ++i) {
    os << "          " << px[i] << ' ' << py[i] << ' ' << pz[i] << '\n';
  }
  os << "        </DataArray>\n"
     << "      </Points>\n"
     << "      <Cells>\n"
     << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
  std::size_t pos = 0;
  for (std::size_t e = 0; e < types.size(); ++e) {
    const std::size_t end = static_cast<std::size_t>(offsets[e]);
    os << "          ";
    for (std::size_t k = pos; k < end; ++k) {
      os << conn[k] << (k + 1 == end ? '\n' : ' ');
    }
    pos = end;
  }
  os << "        </DataArray>\n"
     << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < offsets.size(); ++i) {
    if (i % 12 == 0) os << "          ";
    os << offsets[i] << ((i % 12 == 11 || i + 1 == offsets.size()) ? '\n' : ' ');
  }
  os << "        </DataArray>\n"
     << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
  for (std::size_t i = 0; i < types.size(); ++i) {
    if (i % 16 == 0) os << "          ";
    os << types[i] << ((i % 16 == 15 || i + 1 == types.size()) ? '\n' : ' ');
  }
  os << "        </DataArray>\n"
     << "      </Cells>\n";

  write_cell_data_block(os, in);

  os << "    </Piece>\n"
     << "  </UnstructuredGrid>\n"
     << "</VTKFile>\n";
}

void write_centroid_vtu(const std::string& out_vtu_path, const VtuFieldInputs& in) {
  validate_vtu_inputs(in);
  const std::size_t nc = static_cast<std::size_t>(in.mesh->n_cells);
  std::ofstream os(out_vtu_path);
  if (!os) {
    throw SolverError(ErrCode::InvalidParameter, "cannot open output VTU file", out_vtu_path);
  }
  os << std::setprecision(10);
  os << "<?xml version=\"1.0\"?>\n"
     << "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
     << "  <UnstructuredGrid>\n"
     << "    <Piece NumberOfPoints=\"" << nc << "\" NumberOfCells=\"" << nc << "\">\n"
     << "      <Points>\n"
     << "        <DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">\n";
  for (std::size_t c = 0; c < nc; ++c) {
    os << "          " << in.mesh->cell_centroid[3 * c + 0] << ' '
       << in.mesh->cell_centroid[3 * c + 1] << ' '
       << in.mesh->cell_centroid[3 * c + 2] << '\n';
  }
  os << "        </DataArray>\n"
     << "      </Points>\n"
     << "      <Cells>\n"
     << "        <DataArray type=\"Int64\" Name=\"connectivity\" format=\"ascii\">\n";
  for (std::size_t c = 0; c < nc; ++c) {
    if (c % 16 == 0) os << "          ";
    os << c << ((c % 16 == 15 || c + 1 == nc) ? '\n' : ' ');
  }
  os << "        </DataArray>\n"
     << "        <DataArray type=\"Int64\" Name=\"offsets\" format=\"ascii\">\n";
  for (std::size_t c = 0; c < nc; ++c) {
    if (c % 16 == 0) os << "          ";
    os << (c + 1) << ((c % 16 == 15 || c + 1 == nc) ? '\n' : ' ');
  }
  os << "        </DataArray>\n"
     << "        <DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">\n";
  for (std::size_t c = 0; c < nc; ++c) {
    if (c % 16 == 0) os << "          ";
    os << 1 << ((c % 16 == 15 || c + 1 == nc) ? '\n' : ' ');  // VTK_VERTEX
  }
  os << "        </DataArray>\n"
     << "      </Cells>\n";

  write_cell_data_block(os, in);

  os << "    </Piece>\n"
     << "  </UnstructuredGrid>\n"
     << "</VTKFile>\n";
}

}  // namespace rans
