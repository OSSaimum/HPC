#pragma once

namespace pic1d {

struct Vec3 {
    double x, y, z;

    Vec3 operator+(const Vec3& other) const {
        return {x + other.x, y + other.y, z + other.z};
    }

    Vec3 operator-(const Vec3& other) const {
        return {x - other.x, y - other.y, z - other.z};
    }

    Vec3 operator*(double factor) const {
        return {x * factor, y * factor, z * factor};
    }

    Vec3 operator/(double divisor) const {
        return {x / divisor, y / divisor, z / divisor};
    }

    double norm2() const {
        return x * x + y * y + z * z;
    }
};

inline Vec3 cross(const Vec3& a, const Vec3& b) {
    return {a.y * b.z - a.z * b.y,
            a.z * b.x - a.x * b.z,
            a.x * b.y - a.y * b.x};
}

}  // namespace pic1d
