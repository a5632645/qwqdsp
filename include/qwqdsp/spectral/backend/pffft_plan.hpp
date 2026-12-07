#pragma once
#include <pffft/pffft.h>

#include <algorithm>
#include <cstddef>
#include <limits>
#include <memory>
#include <new>
#include <stdexcept>
#include <utility>

namespace qwqdsp_spectral::detail {

class PffftPlan {
public:
    PffftPlan() = default;

    PffftPlan(const PffftPlan& other)
        : setup_(other.setup_),
          buffer_(Allocate(other.buffer_size_)),
          work_(Allocate(other.buffer_size_)),
          buffer_size_(other.buffer_size_),
          fft_size_(other.fft_size_),
          bin_stride_(other.bin_stride_) {}

    PffftPlan& operator=(const PffftPlan& other) {
        if (this != &other) {
            *this = PffftPlan(other);
        }
        return *this;
    }

    PffftPlan(PffftPlan&&) noexcept = default;
    PffftPlan& operator=(PffftPlan&&) noexcept = default;

    void Init(std::size_t fft_size, pffft_transform_t type) {
        const auto minimum = static_cast<std::size_t>(pffft_min_fft_size(type));
        const auto transform_size = std::max(fft_size, minimum);
        const std::size_t channels = type == PFFFT_REAL ? 1 : 2;
        if (fft_size == 0 || transform_size % fft_size != 0 ||
            transform_size > std::numeric_limits<int>::max() / 2 ||
            transform_size > std::numeric_limits<std::ptrdiff_t>::max() / (channels * sizeof(float)) ||
            !pffft_is_valid_size(static_cast<int>(transform_size), type)) {
            throw std::invalid_argument("Unsupported PFFFT length");
        }

        PffftPlan plan;
        auto* setup = pffft_new_setup(static_cast<int>(transform_size), type);
        if (setup == nullptr) {
            throw std::bad_alloc();
        }
        plan.setup_.reset(setup, pffft_destroy_setup);
        plan.buffer_size_ = channels * transform_size;
        plan.buffer_ = Allocate(plan.buffer_size_);
        plan.work_ = Allocate(plan.buffer_size_);
        plan.fft_size_ = fft_size;
        plan.bin_stride_ = transform_size / fft_size;
        *this = std::move(plan);
    }

    void Transform(pffft_direction_t direction) noexcept {
        pffft_transform_ordered(setup_.get(), Buffer(), Buffer(), work_.get(), direction);
    }

    float* Buffer() noexcept { return buffer_.get(); }
    std::size_t BufferSize() const noexcept { return buffer_size_; }
    std::size_t FFTSize() const noexcept { return fft_size_; }

    // Zero-padding a short FFT spaces its bins by this stride. The inverse
    // inserts zeros between those bins and repeats the original time block.
    std::size_t BinStride() const noexcept { return bin_stride_; }

private:
    using BufferPtr = std::unique_ptr<float, decltype(&pffft_aligned_free)>;

    static BufferPtr Allocate(std::size_t size) {
        if (size == 0) {
            return {nullptr, pffft_aligned_free};
        }
        auto* buffer = static_cast<float*>(pffft_aligned_malloc(size * sizeof(float)));
        if (buffer == nullptr) {
            throw std::bad_alloc();
        }
        return {buffer, pffft_aligned_free};
    }

    std::shared_ptr<const PFFFT_Setup> setup_;
    BufferPtr buffer_{nullptr, pffft_aligned_free};
    BufferPtr work_{nullptr, pffft_aligned_free};
    std::size_t buffer_size_{};
    std::size_t fft_size_{};
    std::size_t bin_stride_{};
};

} // namespace qwqdsp_spectral::detail
