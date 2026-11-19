// Index-list vectors, generation-stamped sets and aligned arrays of pinlp.
// Available under the MIT License; see LICENSE.
//
// IndexedVector.  A full-length value array that is all
// zero at rest plus an index list of the touched positions.  Invariant while
// indexed(): every nonzero position appears exactly once in index()[0, count)
// (a listed position may hold 0 only transiently inside a kernel, or the
// kCancelled marker).  clear() zeroes the listed positions only; a vector
// that left indexed mode (count would exceed indexedFill * dim) is cleared by
// one memset, which is allowed because building it already cost O(dim).
//
// Implementation choices:
//  - set()/add() store kCancelled when the result is exactly 0 so the slot
//    stays "touched"; pack() removes |v| < drop including kCancelled.
//  - reindex() is the O(dim) rebuild used after a dense-loop kernel, which
//    already paid O(dim); it re-enters indexed mode when the fill allows.
//  - setDim() changes the logical dimension without reallocating (the
//    vector must be clear), so one buffer serves minors of varying k.
//
// StampSet: marked(i) == (stamp[i] == generation).
// DoubleArray: 64-byte aligned double storage for SoA kernel arrays.
#ifndef LP_IFACE_PIN_INDEXED_VECTOR_H_
#define LP_IFACE_PIN_INDEXED_VECTOR_H_

#include <cstddef>
#include <cstdint>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

#include "beers/lp/Tolerances.h"

namespace beers { namespace lp {

// 64-byte aligned, zero-initialised double array (no templates on purpose).
// Heap bytes of a container (memory accounting: capacities, not sizes).
template <typename T, typename A>
inline size_t heapBytes(const std::vector<T, A>& v) {
  return v.capacity() * sizeof(T);
}
// Allocator whose construct without arguments default-initializes, so a
// resize does not zero the new entries: for buffers whose entries
// past the live ones are written before they are read (eta pools), the
// pages of their capacity stay untouched until used.  The growth policy is
// std::vector's, as with the default allocator.
template <typename T>
struct UninitAllocator : std::allocator<T> {
  template <typename U>
  struct rebind {
    using other = UninitAllocator<U>;
  };
  UninitAllocator() = default;
  template <typename U>
  UninitAllocator(const UninitAllocator<U>&) noexcept {}
  template <typename U>
  void construct(U* p) noexcept(std::is_nothrow_default_constructible<U>::value) {
    ::new (static_cast<void*>(p)) U;
  }
  template <typename U, typename... Args>
  void construct(U* p, Args&&... args) {
    ::new (static_cast<void*>(p)) U(std::forward<Args>(args)...);
  }
};
template <typename T>
using UninitVector = std::vector<T, UninitAllocator<T>>;
class DoubleArray;
inline size_t heapBytes(const DoubleArray& v);

class DoubleArray {
 public:
  DoubleArray() = default;
  explicit DoubleArray(size_t n) { resize(n); }
  DoubleArray(const DoubleArray& other);
  DoubleArray& operator=(const DoubleArray& other);
  DoubleArray(DoubleArray&& other) noexcept;
  DoubleArray& operator=(DoubleArray&& other) noexcept;
  ~DoubleArray();

  // Keeps the first min(size, n) entries; new entries are 0.  Capacity
  // never shrinks.
  void resize(size_t n);
  // Same growth, new entries indeterminate (pools written before read).
  void resizeUninitialized(size_t n) {
    if (n > capacity_) reserve(n > capacity_ + capacity_ / 2 ? n : capacity_ + capacity_ / 2);
    size_ = n;
  }
  // Ensures capacity >= n without changing size().
  void reserve(size_t n);
  void push_back(double v) {
    if (size_ == capacity_) reserve(capacity_ ? 2 * capacity_ : 16);
    data_[size_++] = v;
  }
  void clear() { size_ = 0; }
  size_t size() const { return size_; }
  size_t capacity() const { return capacity_; }
  double* data() { return data_; }
  const double* data() const { return data_; }
  double& operator[](size_t i) { return data_[i]; }
  double operator[](size_t i) const { return data_[i]; }

 private:
  double* data_ = nullptr;
  size_t size_ = 0;
  size_t capacity_ = 0;
};

inline size_t heapBytes(const DoubleArray& v) { return v.capacity() * sizeof(double); }

class StampSet {
 public:
  void setup(int dim);
  int dim() const { return int(stamp_.size()); }
  void reset() {
    if (++generation_ == INT32_MAX) wrap();
  }
  void mark(int i) { stamp_[i] = generation_; }
  bool marked(int i) const { return stamp_[i] == generation_; }

 private:
  void wrap();
  std::vector<int32_t> stamp_;
  int32_t generation_ = 1;
};

class IndexedVector {
 public:
  // Allocates (or grows) storage for dim entries; the vector is cleared.
  void setup(int dim, double indexedFill = 0.3);
  // Logical dimension change without reallocation; requires a clear vector
  // and dim <= capacity.
  void setDim(int dim);
  // Logical dimension change that keeps the contents (Forrest-Tomlin pivot
  // space).  Growing: storage is extended if needed (values
  // kept).  Shrinking: listed positions >= dim are removed from the index
  // and every value >= dim is zeroed; the vector leaves indexed mode if
  // the remaining count exceeds the new fill limit.
  void resizeKeep(int dim);
  int dim() const { return dim_; }

  double* values() { return val_.data(); }
  const double* values() const { return val_.data(); }
  int32_t* index() { return idx_.data(); }
  const int32_t* index() const { return idx_.data(); }
  int count() const { return count_; }
  bool indexed() const { return indexed_; }
  double operator[](int i) const { return val_[i]; }
  double density() const { return dim_ ? double(count_) / dim_ : 0.0; }

  // Touched-only clear when indexed, else memset.
  void clear();
  // val[i] = v; appends i iff val[i] was 0.
  void set(int i, double v) {
    double* const val = val_.data();
    if (val[i] == 0) {
      if (v == 0) return;
      append(i);
    }
    val[i] = v == 0 ? kCancelled : v;
  }
  // val[i] += v; appends i iff val[i] was 0.
  void add(int i, double v) {
    double* const val = val_.data();
    if (val[i] == 0) {
      if (v == 0) return;
      append(i);
      val[i] = v;
      return;
    }
    const double r = val[i] + v;
    val[i] = r == 0 ? kCancelled : r;
  }
  // Removes entries with |v| < drop (setting them to 0).  O(count) when
  // indexed, O(dim) otherwise (which also rebuilds the index when it fits).
  void pack(double drop);
  // O(dim) rebuild of the index from the values; indexed afterwards iff the
  // fill allows it.  Zero-valued slots are not listed.
  void reindex();
  // Kernel interface: replace the index list wholesale (entries must be
  // distinct; values outside the list must be 0).
  // Kernel interface: index()[0, n) was written in place (distinct
  // positions covering every nonzero); indexed iff n fits the fill limit.
  void adoptIndex(int n) {
    count_ = n;
    indexed_ = n <= limit_;
  }
  // Leaves indexed mode (index maintenance stops until reindex()).
  void dropIndex() { indexed_ = false; }
  // Kernel interface: the caller zeroed every listed position (every
  // position when not indexed); the vector is clear.
  void markCleared() {
    count_ = 0;
    indexed_ = true;
  }
  // Index capacity of indexed mode: an append beyond it leaves the mode.
  int limit() const { return limit_; }
  // Kernel interface: val[i] is 0 and v is not; same as add(i, v).
  void addFresh(int i, double v) {
    append(i);
    val_.data()[i] = v;
  }
  // Copies values and index of other (same dim); this must be clear.
  void copyFrom(const IndexedVector& other);

 private:
  void append(int i) {
    if (!indexed_) return;
    if (count_ >= limit_) {
      indexed_ = false;
      return;
    }
    idx_[count_++] = i;
  }
  DoubleArray val_;
  std::vector<int32_t> idx_;
  int dim_ = 0;
  int count_ = 0;
  int limit_ = 0;
  double fill_ = 0.3;
  bool indexed_ = true;
};

}}  // namespace beers::lp

#endif
