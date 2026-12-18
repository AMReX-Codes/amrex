#ifndef AMREX_ML_NODE_LINOP_K_H_
#define AMREX_ML_NODE_LINOP_K_H_
#include <AMReX_Config.H>

#include <AMReX_FArrayBox.H>
#include <AMReX_LO_BCTYPES.H>

#include <type_traits>

/// \cond DOXYGEN_IGNORE
namespace amrex::nodelap_detail {


    struct GetNode {
        AMREX_GPU_DEVICE Dim3 operator() (Dim3 const& lo, Dim3 const& len, int& offset)
        {
            Dim3 node;
            constexpr int nsten = AMREX_D_TERM(3,*3,*3);
            int icell = offset / nsten;
            node.z =  icell /        (len.x*len.y);
            node.y = (icell - node.z*(len.x*len.y)) /        len.x;
            node.x = (icell - node.z*(len.x*len.y)) - node.y*len.x;
            node.x += lo.x;
            node.y += lo.y;
            node.z += lo.z;
            offset -= icell*nsten;
            return node;
        }
    };

    struct GetNode2 {
        AMREX_GPU_DEVICE Dim3 operator() (int offset, Dim3 const& node)
        {
            // In 2D the offsets are
            //   6 7 8
            //   4 0 5
            //   1 2 3
            constexpr int nstenhalf = AMREX_SPACEDIM == 2 ? 4 : 13;
            if (offset == 0) {
                return node;
            } else {
                if (offset <= nstenhalf) { --offset; }
                Dim3 node2;
                node2.z = offset / 9;
                node2.y = (offset - node2.z*9) / 3;
                node2.x = (offset - node2.z*9) - node2.y*3;
                AMREX_D_TERM(node2.x += node.x-1;,
                             node2.y += node.y-1;,
                             node2.z += node.z-1);
                return node2;
            }
        }
    };


    constexpr int crse_cell = 0; // Do NOT change the values
    constexpr int fine_cell = 1;
    constexpr int crse_node = 0;
    constexpr int crse_fine_node = 1;
    constexpr int fine_node = 2;
    // Dirichlet mask: a node the overset mask marks known.  Other Dirichlet
    // nodes are 1.
    constexpr int overset_node = 2;
}
/// \endcond

namespace amrex {

// A domain face that mlndlap_divu, mlndlap_scale_neumann_bc and mlndlap_applybc treat as a wall: Neumann or inflow.
// The control volumes of its nodes are cut in half.
AMREX_GPU_HOST_DEVICE AMREX_FORCE_INLINE
bool mlndlap_wall_bc (LinOpBCType t) noexcept
{
    return t == LinOpBCType::Neumann || t == LinOpBCType::inflow;
}

//! The faces across which mlndlap_applybc fills ghost nodes: Neumann and inflow.
inline GpuArray<bool,AMREX_SPACEDIM>
mlndlap_reflect_faces (GpuArray<LinOpBCType,AMREX_SPACEDIM> const& bc) noexcept
{
    GpuArray<bool,AMREX_SPACEDIM> r{};
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        r[idim] = mlndlap_wall_bc(bc[idim]);
    }
    return r;
}

//! The domain grown by one cell or node at the faces that mlndlap_bc_doit does not fill.
inline Box
mlndlap_bc_gdomain (Box const& domain, GpuArray<bool,AMREX_SPACEDIM> const& bflo,
                    GpuArray<bool,AMREX_SPACEDIM> const& bfhi) noexcept
{
    Box gdomain = domain;
    for (int idim = 0; idim < AMREX_SPACEDIM; ++idim) {
        if (! bflo[idim]) { gdomain.growLo(idim,1); }
        if (! bfhi[idim]) { gdomain.growHi(idim,1); }
    }
    return gdomain;
}

template <typename T>
void mlndlap_fillbc_cc (Box const& vbx, Array4<T> const& sigma, Box const& domain,
                        GpuArray<LinOpBCType, AMREX_SPACEDIM> bclo,
                        GpuArray<LinOpBCType, AMREX_SPACEDIM> bchi) noexcept
{
    GpuArray<bool,AMREX_SPACEDIM> bflo{{AMREX_D_DECL(bclo[0] != LinOpBCType::Periodic,
                                                     bclo[1] != LinOpBCType::Periodic,
                                                     bclo[2] != LinOpBCType::Periodic)}};
    GpuArray<bool,AMREX_SPACEDIM> bfhi{{AMREX_D_DECL(bchi[0] != LinOpBCType::Periodic,
                                                     bchi[1] != LinOpBCType::Periodic,
                                                     bchi[2] != LinOpBCType::Periodic)}};
    mlndlap_bc_doit(vbx, sigma, domain, bflo, bfhi);
}

template <typename T>
void mlndlap_applybc (Box const& vbx, Array4<T> const& phi, Box const& domain,
                      GpuArray<LinOpBCType, AMREX_SPACEDIM> bclo,
                      GpuArray<LinOpBCType, AMREX_SPACEDIM> bchi) noexcept
{
    mlndlap_bc_doit(vbx, phi, domain, mlndlap_reflect_faces(bclo),
                    mlndlap_reflect_faces(bchi));
}

}

#if (AMREX_SPACEDIM == 1)
#include <AMReX_MLNodeLinOp_1D_K.H>
#elif (AMREX_SPACEDIM == 2)
#include <AMReX_MLNodeLinOp_2D_K.H>
#else
#include <AMReX_MLNodeLinOp_3D_K.H>
#endif

#endif
