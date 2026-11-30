#pragma once

#include "kagen/io.h"

#include <fcntl.h>
#include <sys/stat.h>
#include <unistd.h>

#include <cstdlib>
#include <string>

namespace kagen {
struct CreateTag {};
struct AppendTag {};

namespace tag {
constexpr CreateTag create;
constexpr AppendTag append;
} // namespace tag

template <std::size_t kBufferSize = 1024 * 1024, std::size_t kBufferSizeLimit = kBufferSize - 1024>
class BufferedTextOutput {
public:
    BufferedTextOutput(CreateTag, const std::string& filename)
        : fd_{open(filename.c_str(), O_WRONLY | O_CREAT, S_IRUSR | S_IWUSR)} {
        if (fd_ < 0) {
            throw IOError("cannot write to " + filename);
        }
    }

    BufferedTextOutput(AppendTag, const std::string& filename) : fd_{open(filename.c_str(), O_WRONLY | O_APPEND)} {
        if (fd_ < 0) {
            throw IOError("cannot write to " + filename + " (this is most likely a bug)");
        }
    }

    ~BufferedTextOutput() {
        ForceFlush();
        close(fd_);
    }

    BufferedTextOutput& WriteString(const char* str) {
        for (const char* ch = str; *ch; ++ch) {
            WriteChar(*ch);
        }
        return *this;
    }

    BufferedTextOutput& WriteChar(const char ch) {
        if (static_cast<std::size_t>(buffer_pos_ - buffer_) >= kBufferSizeLimit) {
            ForceFlush();
        }
        *(buffer_pos_)++ = ch;
        return *this;
    }

    template <typename Int>
    BufferedTextOutput& WriteInt(Int value) {
        if (static_cast<std::size_t>(buffer_pos_ - buffer_) >= kBufferSizeLimit) {
            ForceFlush();
        }

        using Unsigned = std::make_unsigned_t<decltype(+value)>;
        Unsigned magnitude = static_cast<Unsigned>(value);
        if constexpr (std::is_signed_v<Int>) {
            if (value < 0) {
                WriteChar('-');
                magnitude = Unsigned{0} - magnitude;
            }
        }
        char rev_buffer[80];

        int pos = 0;
        do {
            rev_buffer[pos++] = magnitude % 10;
            magnitude /= 10;
        } while (magnitude > 0);

        while (pos > 0) {
            *(buffer_pos_++) = '0' + rev_buffer[--pos];
        }
        return *this;
    }

    BufferedTextOutput& WriteFloat(const double value) {
        if (static_cast<std::size_t>(buffer_pos_ - buffer_) >= kBufferSizeLimit) {
            ForceFlush();
        }

        int written = std::snprintf(buffer_pos_, kBufferSize - (buffer_pos_ - buffer_), "%.5lf", value);
        buffer_pos_ += written;
        return *this;
    }

    BufferedTextOutput& WritePreciseFloat(const long double value) {
        if (static_cast<std::size_t>(buffer_pos_ - buffer_) >= kBufferSizeLimit) {
            ForceFlush();
        }

        const std::size_t remaining = kBufferSize - static_cast<std::size_t>(buffer_pos_ - buffer_);

        const int written =
            std::snprintf(buffer_pos_, remaining, "%.*Lg", std::numeric_limits<long double>::max_digits10, value);

        if (written < 0 || static_cast<std::size_t>(written) >= remaining) {
            throw IOError("failed to format floating-point value");
        }

        buffer_pos_ += written;
        return *this;
    }

    BufferedTextOutput& Flush() {
        if (static_cast<std::size_t>(buffer_pos_ - buffer_) >= kBufferSizeLimit) {
            ForceFlush();
        }
        return *this;
    }

private:
    void ForceFlush() {
        [[maybe_unused]] auto nbytes_writte = write(fd_, buffer_, buffer_pos_ - buffer_);
        buffer_pos_                         = buffer_;
    }

    int   fd_;
    char  buffer_[kBufferSize]{0};
    char* buffer_pos_{buffer_};
};
} // namespace kagen
