#ifndef LINALG_HPP__
#define LINALG_HPP__

template <class T>
struct m3;

template <class T>
struct q;

template <class T>
struct v3 {
    T x, y, z;

    v3<T> normalized() const {
        T n = norm();
        
        return {
            x / n,
            y / n,
            z / n
        };
    }

    T norm() const {
        return sqrt(x * x + y * y + z * z);
    }

    m3<T> cross() const {
        return {
            0, -z, y,
            z, 0, -x,
            -y, x, 0
        };
    };

    bool operator==(v3<T> o) const {
        return x == o.x && y == o.y && z == o.z;
    }

    v3<T> operator*(T f) const {
        return {
            x * f,
            y * f,
            z * f
        };
    }

    v3<T> operator-(v3<T> o) const {
        return {
            x - o.x,
            y - o.y,
            z - o.z
        };
    }

    v3<T> operator+(v3<T> o) const {
        return {
            x + o.x,
            y + o.y,
            z + o.z
        };
    }
};

template <class T>
struct q {
    T q0, q1, q2, q3;

    static q<T> identity() {
        return {
            1,
            0,
            0,
            0
        };
    }

    q<T> normalized() const {
        T n = norm();

        return {
            q0 / n,
            q1 / n,
            q2 / n,
            q3 / n
        };
    }

    T norm() const {
        return sqrt(q0*q0 + q1*q1 + q2*q2 + q3*q3);
    }

    bool operator==(q<T> o) const {
        return q0 == o.q0 && q1 == o.q1 && q2 == o.q2 && q3 == o.q3;
    }

    static q<T> rotation(v3<T> axis, T angle) {
        T s = sin(angle / 2);

        return {
            cos(angle / 2),
            s * axis.x,
            s * axis.y,
            s * axis.z
        };
    }

    v3<T> qv() const {
        return {
            q1, q2, q3
        };
    }

    q<T> deriv(v3<T> omega) const {
        T two = 2;
        T p = omega.x;
        T q = omega.y;
        T r = omega.z;

        return {
            (0      - p * q1 - q * q2 - r * q3) / two,
            (p * q0 + 0      + r * q2 - q * q3) / two,
            (q * q0 - r * q1 + 0      + p * q3) / two,
            (r * q0 + q * q1 - p * q2 + 0) / two,
        };
    }

    // If this is your attitude quaternion, this converts a vector 
    // expressed in body coordinates to one in inertial coordinates.
    m3<T> rotation_matrix() const {
        // Darn you Zipfel!
        // return m3<T>{
        //     q0*q0 + q1*q1 - q2*q2 - q3*q3, 2 * (q1*q2 - q0*q3), 2 * (q1*q3 + q0*q2),
        //     2 * (q1*q2 + q0*q3), q0*q0 - q1*q1 + q2*q2 - q3*q3, 2 * (q2*q3 - q0*q1),
        //     2 * (q1*q3 - q0*q2), 2 * (q2*q3 + q0*q1), q0*q0 - q1*q1 - q2*q2 + q3*q3
        // };
        T o = 1;
        T t = T(2) / (q0*q0 + q1*q1 + q2*q2 + q3*q3);
        T qr = q0;
        T qi = q1;
        T qj = q2;
        T qk = q3;

        return m3<T>{
            o - t * (qj*qj + qk*qk), t * (qi*qj - qk*qr), t * (qi*qk + qj*qr),
            t * (qi*qj + qk*qr), o - t * (qi * qi + qk * qk), t * (qj*qk - qi*qr),
            t * (qi*qk - qj*qr), t * (qj*qk + qi*qr), o - t * (qi*qi + qj*qj)
        };
    }

    q<T> operator+(q<T> o) const {
        return {
            q0 + o.q0,
            q1 + o.q1,
            q2 + o.q2,
            q3 + o.q3
        };
    }
};

template <class T>
struct m2 {
    T m00, m01, m10, m11;

    T det() const {
        return m00 * m11 - m01 * m10;
    }
};

template <class T>
struct m3 {
    T m00, m01, m02, m10, m11, m12, m20, m21, m22;

    static m3<T> diag(v3<T> v) {
        return {
            v.x, 0, 0,
            0, v.y, 0,
            0, 0, v.z
        };
    }

    T det() const {
        return m00 * m2<T>{m11, m12, m21, m22}.det() - 
            m01 * m2<T>{m10, m12, m20, m22}.det() + 
            m02 * m2<T>{m10, m11, m20, m21}.det();
    }

    m3<T> operator/(T f) const {
        return {
            m00 / f, m01 / f, m02 / f,
            m10 / f, m11 / f, m12 / f,
            m20 / f, m21 / f, m22 / f
        };
    }

    m3<T> operator*(T f) const {
        return {
            m00 * f, m01 * f, m02 * f, 
            m10 * f, m11 * f, m12 * f, 
            m20 * f, m21 * f, m22 * f
        };
    }

    v3<T> operator*(v3<T> v) const {
        return {
            m00 * v.x + m01 * v.y + m02 * v.z,
            m10 * v.x + m11 * v.y + m12 * v.z,
            m20 * v.x + m21 * v.y + m22 * v.z
        };
    };

    m3<T> operator*(m3<T> o) const {
        return {
            m00 * o.m00 + m01 * o.m10 + m02 * o.m20, /**/ m00 * o.m01 + m01 * o.m11 + m02 * o.m21, /**/ m00 * o.m02 + m01 * o.m12 + m02 * o.m22, 
            m10 * o.m00 + m11 * o.m10 + m12 * o.m20, /**/ m10 * o.m01 + m11 * o.m11 + m12 * o.m21, /**/ m10 * o.m02 + m11 * o.m12 + m12 * o.m22, 
            m20 * o.m00 + m21 * o.m10 + m22 * o.m20, /**/ m20 * o.m01 + m21 * o.m11 + m22 * o.m21, /**/ m20 * o.m02 + m21 * o.m12 + m22 * o.m22
        };
    }

    m3<T> operator+(m3<T> o) const {
        return {
            m00 + o.m00, m01 + o.m01, m02 + o.m02,
            m10 + o.m10, m11 + o.m11, m12 + o.m12,
            m20 + o.m20, m21 + o.m21, m22 + o.m22
        };
    }

    bool operator==(m3<T> o) const {
        return m00 == o.m00 && m01 == o.m01 && m02 == o.m02 && 
               m10 == o.m10 && m11 == o.m11 && m12 == o.m12 && 
               m20 == o.m20 && m21 == o.m21 && m22 == o.m22;
    }

    m3<T> transpose() const {
        return {
            m00, m10, m20,
            m01, m11, m21,
            m02, m12, m22
        };
    }

    m3<T> inverse() const {
        auto a11 = m00;
        auto a12 = m01;
        auto a13 = m02;

        auto a21 = m10;
        auto a22 = m11;
        auto a23 = m12;

        auto a31 = m20;
        auto a32 = m21;
        auto a33 = m22;

        return m3<T>{
            m2<T>{a22, a23, a32, a33}.det(), m2<T>{a13, a12, a33, a32}.det(), m2<T>{a12, a13, a22, a23}.det(), 
            m2<T>{a23, a21, a33, a31}.det(), m2<T>{a11, a13, a31, a33}.det(), m2<T>{a13, a11, a23, a21}.det(), 
            m2<T>{a21, a22, a31, a32}.det(), m2<T>{a12, a11, a32, a31}.det(), m2<T>{a11, a12, a21, a22}.det()
        } / det();
    };
};

#endif