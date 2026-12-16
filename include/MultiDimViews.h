// Copyright 2017 National Technology & Engineering Solutions of Sandia, LLC
// (NTESS), National Renewable Energy Laboratory, University of Texas Austin,
// Northwest Research Associates. Under the terms of Contract DE-NA0003525
// with NTESS, the U.S. Government retains certain rights in this software.
//
// This software is released under the BSD 3-clause license. See LICENSE file
// for more details.
//

#ifndef MultiDimViews_h
#define MultiDimViews_h

#include <KokkosInterface.h>

namespace sierra {
namespace kynema_ugf {

struct NumNeededViews
{
  unsigned num1DViews;
  unsigned num2DViews;
  unsigned num3DViews;
};

KOKKOS_FUNCTION
inline size_t
adjust_up_to_alignment_boundary(size_t input, size_t alignment)
{
  size_t remainder = input % alignment;
  if (remainder > 0) {
    return input + alignment - remainder;
  }
  return input;
}

template <
  typename T,
  typename TEAMHANDLETYPE = DeviceTeamHandleType,
  typename SHMEM = DeviceShmem>
class MultiDimViews
{
public:
  using SharedMemView1D = SharedMemView<T*, SHMEM>;
  using SharedMemView2D = SharedMemView<T**, SHMEM>;
  using SharedMemView3D = SharedMemView<T***, SHMEM>;

  static constexpr unsigned bytesPerUnsigned = sizeof(unsigned);

  KOKKOS_FUNCTION
  MultiDimViews(
    const TEAMHANDLETYPE& /*team*/,
    unsigned /* maxOrdinal */,
    const NumNeededViews& numNeededViews)
    : views_1D_size(0), views_2D_size(0), views_3D_size(0)
  {
    STK_NGP_ThrowRequireMsg(
      (numNeededViews.num1DViews <= maxViewsPerDim &&
       numNeededViews.num2DViews <= maxViewsPerDim &&
       numNeededViews.num3DViews <= maxViewsPerDim),
      "Number of requested views exceed maxViewsPerDim");
#if !defined(KOKKOS_ENABLE_GPU)
    for (unsigned i = 0; i < numNeededViews.num1DViews; ++i) {
      views_1D[i] = nullptr;
    }
    for (unsigned i = 0; i < numNeededViews.num2DViews; ++i) {
      views_2D[i] = nullptr;
    }
    for (unsigned i = 0; i < numNeededViews.num3DViews; ++i) {
      views_3D[i] = nullptr;
    }
#else
    for (unsigned i = 0; i < numNeededViews.num1DViews; ++i) {
      new (&views_1D[i]) SharedMemView1D;
    }
    for (unsigned i = 0; i < numNeededViews.num2DViews; ++i) {
      new (&views_2D[i]) SharedMemView2D;
    }
    for (unsigned i = 0; i < numNeededViews.num3DViews; ++i) {
      new (&views_3D[i]) SharedMemView3D;
    }
#endif
  }

  KOKKOS_FUNCTION
  ~MultiDimViews()
  {
#if !defined(KOKKOS_ENABLE_GPU)
    for (unsigned i = 0; i < get_num_1D_views(); ++i) {
      delete views_1D[i];
    }
    for (unsigned i = 0; i < get_num_2D_views(); ++i) {
      delete views_2D[i];
    }
    for (unsigned i = 0; i < get_num_3D_views(); ++i) {
      delete views_3D[i];
    }
#endif
  }

  KOKKOS_FUNCTION
  static size_t
  bytes_needed(unsigned maxOrdinal, const NumNeededViews& numNeededViews)
  {
    return (maxOrdinal + 1) * sizeof(unsigned) +
           numNeededViews.num1DViews * sizeof(SharedMemView1D) +
           numNeededViews.num2DViews * sizeof(SharedMemView2D) +
           numNeededViews.num3DViews * sizeof(SharedMemView3D) +
           sizeof(SharedMemView<int*, SHMEM>) +
           sizeof(SharedMemView<SharedMemView1D>) +
           sizeof(SharedMemView<SharedMemView2D>) +
           sizeof(SharedMemView<SharedMemView3D>);
  }

  KOKKOS_FUNCTION
  SharedMemView1D& get_scratch_view_1D(unsigned ordinal)
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_1D[indices[ordinal]];
#else
    return views_1D[indices[ordinal]];
#endif
  }

  KOKKOS_FUNCTION
  SharedMemView2D& get_scratch_view_2D(unsigned ordinal)
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_2D[indices[ordinal]];
#else
    return views_2D[indices[ordinal]];
#endif
  }

  KOKKOS_FUNCTION
  SharedMemView3D& get_scratch_view_3D(unsigned ordinal)
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_3D[indices[ordinal]];
#else
    return views_3D[indices[ordinal]];
#endif
  }

  KOKKOS_FUNCTION
  void add_1D_view(unsigned ordinal, const SharedMemView1D& view)
  {
    STK_NGP_ThrowRequire(ordinal < maxFieldOrdinals);
#if !defined(KOKKOS_ENABLE_GPU)
    views_1D[views_1D_size] = new SharedMemView1D;
    *views_1D[views_1D_size] = view;
#else
    views_1D[views_1D_size] = view;
#endif
    indices[ordinal] = views_1D_size;
    ++views_1D_size;
  }

  KOKKOS_FUNCTION
  void add_2D_view(unsigned ordinal, const SharedMemView2D& view)
  {
    STK_NGP_ThrowRequire(ordinal < maxFieldOrdinals);
#if !defined(KOKKOS_ENABLE_GPU)
    views_2D[views_2D_size] = new SharedMemView2D;
    *views_2D[views_2D_size] = view;
#else
    views_2D[views_2D_size] = view;
#endif
    indices[ordinal] = views_2D_size;
    ++views_2D_size;
  }

  KOKKOS_FUNCTION
  void add_3D_view(unsigned ordinal, const SharedMemView3D& view)
  {
    STK_NGP_ThrowRequire(ordinal < maxFieldOrdinals);
#if !defined(KOKKOS_ENABLE_GPU)
    views_3D[views_3D_size] = new SharedMemView3D;
    *views_3D[views_3D_size] = view;
#else
    views_3D[views_3D_size] = view;
#endif
    indices[ordinal] = views_3D_size;
    ++views_3D_size;
  }

  KOKKOS_FUNCTION
  const SharedMemView1D& get_1D_view_by_index(unsigned idx) const
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_1D[idx];
#else
    return views_1D[idx];
#endif
  }

  KOKKOS_FUNCTION
  const SharedMemView2D& get_2D_view_by_index(unsigned idx) const
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_2D[idx];
#else
    return views_2D[idx];
#endif
  }

  KOKKOS_FUNCTION
  const SharedMemView3D& get_3D_view_by_index(unsigned idx) const
  {
#if !defined(KOKKOS_ENABLE_GPU)
    return *views_3D[idx];
#else
    return views_3D[idx];
#endif
  }

  KOKKOS_FUNCTION unsigned get_num_1D_views() const { return views_1D_size; }
  KOKKOS_FUNCTION unsigned get_num_2D_views() const { return views_2D_size; }
  KOKKOS_FUNCTION unsigned get_num_3D_views() const { return views_3D_size; }

public:
  // Lives on the device stack of face/elem assembly kernels, whose stack size
  // is bounded by the limit set in Simulation; keep it small. The largest
  // per-dimension count requested by any algorithm in the GPU test suite is 5.
#if !defined(KOKKOS_ENABLE_GPU)
  static const unsigned maxViewsPerDim = 25;
#else
  static const unsigned maxViewsPerDim = 12;
#endif
  static const unsigned maxFieldOrdinals = 256;

  static_assert(maxViewsPerDim <= 255, "indices must fit in unsigned char");
  unsigned char indices[maxFieldOrdinals];
#if !defined(KOKKOS_ENABLE_GPU)
  SharedMemView1D* views_1D[maxViewsPerDim];
  SharedMemView2D* views_2D[maxViewsPerDim];
  SharedMemView3D* views_3D[maxViewsPerDim];
#else
  SharedMemView1D views_1D[maxViewsPerDim];
  SharedMemView2D views_2D[maxViewsPerDim];
  SharedMemView3D views_3D[maxViewsPerDim];
#endif
  unsigned views_1D_size;
  unsigned views_2D_size;
  unsigned views_3D_size;
};

} // namespace kynema_ugf
} // namespace sierra

#endif
