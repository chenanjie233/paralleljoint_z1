#include <array>
#include <cmath>
#include <iostream>
#include <limits>

class ParallelAnkle {
public:
    struct IKResult {
        double theta1;
        double theta2;
        int error_state;
    };

    using Vec2 = std::array<double, 2>;
    using Vec3 = std::array<double, 3>;
    using Mat2 = std::array<std::array<double, 2>, 2>;
    using Mat3 = std::array<std::array<double, 3>, 3>;

    ParallelAnkle() {
        h0 = {0.0, 0.0, 0.0};
        ra01 = {0.04876, 0.0, 0.15833};
        ra02 = {0.04876, 0.0, 0.24138};

        rb01 = {0.04876, 0.02113, 0.14496};
        rb02 = {0.04876, -0.02349, 0.24994};
        lbar1 = norm(sub(rb01, ra01));
        lbar2 = norm(sub(rb02, ra02));

        const double cz = 0.0;
        lspace = 0.036;
        rc01 = {0.05, lspace * 0.5, cz};
        rc02 = {0.05, -lspace * 0.5, cz};
        hc01 = sub(rc01, h0);
        hc02 = sub(rc02, h0);

        lrod1 = norm(sub(rb01, rc01));
        lrod2 = norm(sub(rb02, rc02));

        re01 = {0.07, lspace * 0.5, cz};
        re02 = {0.07, -lspace * 0.5, cz};
        he01 = sub(re01, h0);
        he02 = sub(re02, h0);

        rab01_y = {0.0, lbar1, 0.0};
        rab02_y = {0.0, -lbar2, 0.0};

        m01 = -0.564152694177617;
        m02 = -0.34945446040261596;

        pitch_range = {-0.2, 0.14};
        roll_range = {-0.08, 0.08};
    }

    Mat3 RyPlot(double pitch) const {
        const double c = std::cos(pitch);
        const double s = std::sin(pitch);
        return {{{c, 0.0, s}, {0.0, 1.0, 0.0}, {-s, 0.0, c}}};
    }

    Mat3 RxPlot(double roll) const {
        const double c = std::cos(roll);
        const double s = std::sin(roll);
        return {{{1.0, 0.0, 0.0}, {0.0, c, -s}, {0.0, s, c}}};
    }

    Mat3 xrot(double pitch, double roll) const {
        return mul(RyPlot(pitch), RxPlot(roll));
    }

    IKResult ik(double pitch, double roll) const {
        int error_state = 0;

        const Vec3 rh = mul(RyPlot(pitch), h0);
        const Vec3 rc1 = add(rh, mul(xrot(pitch, roll), hc01));
        const Vec3 rac1 = sub(rc1, ra01);
        const double c1 = -(lrod1 * lrod1 - lbar1 * lbar1 - rac1[0] * rac1[0] - rac1[1] * rac1[1] - rac1[2] * rac1[2]) /
                          (2.0 * lbar1);

        const double a1 = rac1[1];
        const double b1 = rac1[2];

        double disc = b1 * b1 * c1 * c1 - (a1 * a1 + b1 * b1) * (c1 * c1 - a1 * a1);
        if (disc < 0.0) {
            disc = 1e-4;
            error_state = 1;
        }

        double ss = (b1 * c1 + std::sqrt(disc)) / (a1 * a1 + b1 * b1);
        if (ss < -1.0) {
            ss = -1.0;
            error_state = 2;
        } else if (ss > 1.0) {
            ss = 1.0;
            error_state = 3;
        }
        const double theta1 = std::asin(ss) - m01;

        const Vec3 rc2 = add(rh, mul(xrot(pitch, roll), hc02));
        const Vec3 rac2 = sub(rc2, ra02);
        const double c2 = (lrod2 * lrod2 - rac2[0] * rac2[0] - rac2[1] * rac2[1] - lbar2 * lbar2 - rac2[2] * rac2[2]) /
                          (2.0 * lbar2);

        const double a2 = rac2[1];
        const double b2 = rac2[2];

        disc = b2 * b2 * c2 * c2 - (a2 * a2 + b2 * b2) * (c2 * c2 - a2 * a2);
        if (disc < 0.0) {
            disc = 0.0;
            error_state = 4;
        }

        ss = (b2 * c2 - std::sqrt(disc)) / (a2 * a2 + b2 * b2);
        if (ss < -1.0) {
            ss = -1.0;
            error_state = 5;
        } else if (ss > 1.0) {
            ss = 1.0;
            error_state = 6;
        }

        const double theta2 = std::asin(ss) - m02;
        return {theta1, theta2, error_state};
    }

private:
    Vec3 h0{};
    Vec3 ra01{}, ra02{};
    Vec3 rb01{}, rb02{};
    double lbar1 = 0.0;
    double lbar2 = 0.0;

    double lspace = 0.0;
    Vec3 rc01{}, rc02{};
    Vec3 hc01{}, hc02{};

    double lrod1 = 0.0;
    double lrod2 = 0.0;

    Vec3 re01{}, re02{};
    Vec3 he01{}, he02{};

    Vec3 rab01_y{}, rab02_y{};

    double m01 = 0.0;
    double m02 = 0.0;

    std::array<double, 2> pitch_range{};
    std::array<double, 2> roll_range{};

    static Vec3 add(const Vec3& a, const Vec3& b) {
        return {a[0] + b[0], a[1] + b[1], a[2] + b[2]};
    }

    static Vec3 sub(const Vec3& a, const Vec3& b) {
        return {a[0] - b[0], a[1] - b[1], a[2] - b[2]};
    }

    static double dot(const Vec3& a, const Vec3& b) {
        return a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    }

    static double norm(const Vec3& v) {
        return std::sqrt(dot(v, v));
    }

    static Vec3 mul(const Mat3& m, const Vec3& v) {
        return {
            m[0][0] * v[0] + m[0][1] * v[1] + m[0][2] * v[2],
            m[1][0] * v[0] + m[1][1] * v[1] + m[1][2] * v[2],
            m[2][0] * v[0] + m[2][1] * v[1] + m[2][2] * v[2]
        };
    }

    static Mat3 mul(const Mat3& a, const Mat3& b) {
        Mat3 out{};
        for (int i = 0; i < 3; ++i) {
            for (int j = 0; j < 3; ++j) {
                out[i][j] = 0.0;
                for (int k = 0; k < 3; ++k) {
                    out[i][j] += a[i][k] * b[k][j];
                }
            }
        }
        return out;
    }

};

// int main() {
//     ParallelAnkle par;

//     const auto ik0 = par.ik(0.0, 0.0); //输入换关节位置 pitch, roll，输出换关节角度 theta1, theta2 和 error_state
//     std::cout << "ik(0,0): theta1=" << ik0.theta1 << ", theta2=" << ik0.theta2
//               << ", state=" << ik0.error_state << '\n';

//     return 0;
// }
