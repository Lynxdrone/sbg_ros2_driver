/*!
 * \file          device_clock_mapper.h
 * \brief         Map the SBG device clock (us since boot) onto the host clock.
 *
 * The host arrival time of a log is   host = device + offset + latency,  latency >= 0,
 * where latency (serial transfer + driver polling) is noisy and only bounded from below.
 * The minimum of (host - device) over short blocks approximates the offset with near zero
 * latency. A robust line through the block minima of a sliding window (60 s) follows
 * the clock drift between device and host; the window restarts if the host clock is slewed. Stamps derived from it carry the precision of the device
 * clock instead of the jitter of the driver's polling loop.
 */

#ifndef SBG_ROS_DEVICE_CLOCK_MAPPER_H
#define SBG_ROS_DEVICE_CLOCK_MAPPER_H

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <deque>
#include <limits>
#include <vector>

namespace sbg
{
class DeviceClockMapper
{
public:
  /*!
   * Unwrap the 32 bit device time stamp (us), rolls over every ~71 min.
   * Works for time stamps slightly older than the newest one as well.
   *
   * \param[in] device_us   Device time stamp in microseconds.
   * \return                Unwrapped device time in nanoseconds.
   */
  int64_t unwrap(uint32_t device_us)
  {
    if (!have_last_)
    {
      have_last_    = true;
      last_raw_     = device_us;
      last_unwrap_  = static_cast<int64_t>(device_us);
    }
    const int32_t diff = static_cast<int32_t>(device_us - last_raw_);
    const int64_t unwrapped = last_unwrap_ + diff;
    if (diff > 0)
    {
      last_raw_     = device_us;
      last_unwrap_  = unwrapped;
    }
    return unwrapped * 1000;
  }

  /*!
   * Add a pair (device time, host arrival time). Only samples newer than all
   * previous ones are used, so re-stamping an old device time is harmless.
   *
   * \param[in] device_ns   Unwrapped device time [ns].
   * \param[in] host_ns     Host time at which the log was received [ns].
   */
  void addSample(int64_t device_ns, int64_t host_ns)
  {
    if (device_ns <= newest_device_ns_)
    {
      return;
    }
    newest_device_ns_ = device_ns;
    const double r = static_cast<double>(host_ns - device_ns);

    // reset on host clock steps or device reboot
    if (valid_ && std::fabs(r - offset(device_ns)) > kResetThreshold)
    {
      reset();
      newest_device_ns_ = device_ns;
    }
    if (!block_active_)
    {
      block_active_ = true;
      block_start_  = device_ns;
      block_min_r_  = r;
      block_min_d_  = device_ns;
    }
    else if (r < block_min_r_)
    {
      block_min_r_  = r;
      block_min_d_  = device_ns;
    }
    if (!valid_ || points_.empty())
    {
      // no fit yet: use the running minimum of the current block
      valid_  = true;
      x_ref_  = static_cast<double>(device_ns);
      a_      = 0.0;
      b_      = block_min_r_;
    }
    if (device_ns - block_start_ >= kBlockNs)
    {
      // The host clock is being slewed (e.g. NTP) if several blocks in a row are far
      // off the current mapping: restart the window from the newest points so the
      // fit follows quickly.
      if (points_.size() >= kMinPointsForCheck &&
          std::fabs(block_min_r_ - offset(block_min_d_)) > kSlewThreshold)
      {
        if (++num_off_blocks_ >= kOffBlocksForRestart)
        {
          while (points_.size() > kOffBlocksForRestart)
          {
            points_.pop_front();
          }
          num_off_blocks_ = 0;
        }
      }
      else
      {
        num_off_blocks_ = 0;
      }
      points_.push_back({static_cast<double>(block_min_d_), block_min_r_});
      while (points_.size() > kMaxPoints)
      {
        points_.pop_front();
      }
      block_active_ = false;
      fit(device_ns);
    }
  }

  /*!
   * \return true once at least one sample was received.
   */
  bool valid() const { return valid_; }

  /*!
   * Convert device time to host time.
   *
   * \param[in] device_ns   Unwrapped device time [ns].
   * \return                Host time [ns].
   */
  int64_t toHost(int64_t device_ns) const
  {
    return device_ns + static_cast<int64_t>(std::llround(offset(device_ns)));
  }

  void reset()
  {
    points_.clear();
    num_off_blocks_   = 0;
    valid_            = false;
    block_active_     = false;
    newest_device_ns_ = std::numeric_limits<int64_t>::min();
  }

private:
  struct Point
  {
    double d;
    double r;
  };

  // Long window for a steady host clock (device and host crystals: the mapping is a line).
  // If the host clock is slewed (NTP: seen up to 0.55 %), the window restarts.
  static constexpr int64_t  kBlockNs              = 500000000;  // 0.5 s per block minimum
  static constexpr size_t   kMaxPoints            = 120;        // 60 s window
  static constexpr size_t   kMinPointsForCheck    = 8;
  static constexpr double   kSlewThreshold        = 1.5e6;      // [ns] block off the mapping
  static constexpr size_t   kOffBlocksForRestart  = 4;
  static constexpr double   kMaxDrift       = 10000e-6;   // clamp drift estimate to +-1 % (NTP slewing seen up to 0.55 %)
  static constexpr double   kResetThreshold = 0.5e9;      // [ns]
  static constexpr double   kConvergeNs     = 2e9;        // converge to a new fit within 2 s
  static constexpr double   kMaxBlend       = 5e6;        // larger corrections jump [ns]

  double offset(int64_t device_ns) const
  {
    return a_ * (static_cast<double>(device_ns) - x_ref_) + b_;
  }

  /*!
   * Robust fit of the block minima: the drift is the median of all pairwise slopes
   * (Theil-Sen), the level the median of the newest points. A step in the latency
   * (e.g. USB scheduling change) or a stalled block then shifts the stamps
   * instead of tilting the whole line.
   * The new fit is not applied as a jump: the mapping stays continuous at the
   * current time and converges to the new fit within kConvergeNs by a small rate change.
   */
  void fit(int64_t now_device_ns)
  {
    const double now = static_cast<double>(now_device_ns);
    const double old_offset = offset(now_device_ns);
    if (points_.size() < 2)
    {
      x_ref_ = points_.back().d;
      a_ = 0.0;
      b_ = points_.back().r;
      return;
    }
    std::vector<double> v;
    v.reserve(points_.size() * points_.size() / 2);
    for (size_t i = 0; i < points_.size(); i++)
    {
      for (size_t j = i + 1; j < points_.size(); j++)
      {
        const double dx = points_[j].d - points_[i].d;
        if (dx > 0)
        {
          v.push_back((points_[j].r - points_[i].r) / dx);
        }
      }
    }
    a_ = v.empty() ? 0.0 : median(&v);
    a_ = std::max(-kMaxDrift, std::min(kMaxDrift, a_));
    // level: low percentile of the detrended block minima. The driver reads the port on
    // a host timer, so every log waits 0..1 timer period; with clock drift the block
    // minima form a staircase whose lower corners (zero wait) lie on the true line.
    v.clear();
    for (const auto &p : points_)
    {
      v.push_back(p.r - a_ * (p.d - x_ref_));
    }
    const size_t k = v.size() / 10;
    std::nth_element(v.begin(), v.begin() + k, v.end());
    const double level = v[k];
    const double target = level + a_ * (now - x_ref_);
    // blend towards the new fit unless it is the very first fit or a big jump
    if (points_.size() >= 3 && std::fabs(target - old_offset) < kMaxBlend)
    {
      a_ += (target - old_offset) / kConvergeNs;
      b_  = old_offset;
    }
    else
    {
      b_ = target;
    }
    x_ref_ = now;
  }

  static double median(std::vector<double> *v)
  {
    const size_t m = v->size() / 2;
    std::nth_element(v->begin(), v->begin() + m, v->end());
    return (*v)[m];
  }

  bool              have_last_{false};
  uint32_t          last_raw_{0};
  int64_t           last_unwrap_{0};

  bool              valid_{false};
  int64_t           newest_device_ns_{std::numeric_limits<int64_t>::min()};
  bool              block_active_{false};
  int64_t           block_start_{0};
  double            block_min_r_{0};
  int64_t           block_min_d_{0};
  std::deque<Point> points_;
  size_t            num_off_blocks_{0};
  double            x_ref_{0};
  double            a_{0};
  double            b_{0};
};
}  // namespace sbg

#endif  // SBG_ROS_DEVICE_CLOCK_MAPPER_H
