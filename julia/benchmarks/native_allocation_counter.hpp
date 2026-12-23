#pragma once
#include <cstdint>
#include <cstdlib>
#include <new>
#ifdef _WIN32
#include <malloc.h>
#endif
namespace allocation_probe {
thread_local bool enabled = false;
thread_local std::uint64_t calls = 0, bytes = 0;
void record(std::size_t n) {
  if (enabled) {
    ++calls;
    bytes += n;
  }
}
void reset() { calls = bytes = 0; }
} // namespace allocation_probe
void *operator new(std::size_t n) {
  allocation_probe::record(n);
  if (void *p = std::malloc(n ? n : 1))
    return p;
  throw std::bad_alloc();
}
void *operator new[](std::size_t n) { return ::operator new(n); }
void operator delete(void *p) noexcept { std::free(p); }
void operator delete[](void *p) noexcept { std::free(p); }
void operator delete(void *p, std::size_t) noexcept { std::free(p); }
void operator delete[](void *p, std::size_t) noexcept { std::free(p); }
void *operator new(std::size_t n, std::align_val_t alignment) {
  allocation_probe::record(n);
#ifdef _WIN32
  if (void *p = _aligned_malloc(n ? n : 1, static_cast<std::size_t>(alignment)))
    return p;
#else
  void *p = nullptr;
  if (posix_memalign(&p, static_cast<std::size_t>(alignment), n ? n : 1) == 0)
    return p;
#endif
  throw std::bad_alloc();
}
void *operator new[](std::size_t n, std::align_val_t a) {
  return ::operator new(n, a);
}
void operator delete(void *p, std::align_val_t) noexcept {
#ifdef _WIN32
  _aligned_free(p);
#else
  std::free(p);
#endif
}
void operator delete[](void *p, std::align_val_t a) noexcept {
  ::operator delete(p, a);
}
void operator delete(void *p, std::size_t, std::align_val_t a) noexcept {
  ::operator delete(p, a);
}
void operator delete[](void *p, std::size_t, std::align_val_t a) noexcept {
  ::operator delete(p, a);
}
