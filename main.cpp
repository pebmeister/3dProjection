#include <iostream>
#include <vector>
#include <cstdint>
#include <array>
#include <cmath>
#include <format>

struct Fix16 {
    int32_t value{0};

    constexpr Fix16() = default;
    constexpr explicit Fix16(int32_t val) : value(val) {}

    static constexpr Fix16 from_int(int32_t i) {
        return Fix16{i << 16};
    }

    static constexpr Fix16 from_float(float f) {
        return Fix16{static_cast<int32_t>(f * 65536.0f)};
    }

    constexpr float to_float() const {
        return static_cast<float>(value) / 65536.0f;
    }

    constexpr int32_t to_int() const {
        return value >> 16;
    }
};

constexpr Fix16 fix16_mul(Fix16 a, Fix16 b) {
    int64_t prod = static_cast<int64_t>(a.value) * b.value;
    return Fix16{static_cast<int32_t>(prod >> 16)};
}

constexpr Fix16 fix16_div(Fix16 num, Fix16 den) {
    if (den.value == 0) return Fix16{0};
    int64_t shifted_num = static_cast<int64_t>(num.value) << 16;
    return Fix16{static_cast<int32_t>(shifted_num / den.value)};
}

constexpr Fix16 fix16_add(Fix16 a, Fix16 b) { return Fix16{a.value + b.value}; }
constexpr Fix16 fix16_sub(Fix16 a, Fix16 b) { return Fix16{a.value - b.value}; }

constexpr std::array<Fix16, 91> SIN_LUT = [] {
    std::array<Fix16, 91> table{};
    for (int i = 0; i <= 90; ++i) {
        float rad = static_cast<float>(i) * 3.14159265f / 180.0f;
        table[i] = Fix16::from_float(std::sin(rad));
    }
    return table;
}();

constexpr Fix16 fix16_sin(int deg) {
    deg = (deg % 360 + 360) % 360;
    if (deg <= 90)  return SIN_LUT[deg];
    if (deg <= 180) return SIN_LUT[180 - deg];
    if (deg <= 270) return Fix16{-SIN_LUT[deg - 180].value};
    return Fix16{-SIN_LUT[360 - deg].value};
}

constexpr Fix16 fix16_cos(int deg) {
    return fix16_sin(deg + 90);
}

struct Point3D {
    Fix16 x, y, z;
};

struct Point2D {
    Fix16 x, y;
};

struct Matrix4x4 {
    std::array<std::array<Fix16, 4>, 4> m{};

    static constexpr Matrix4x4 identity() {
        Matrix4x4 mat{};
        for (int i = 0; i < 4; ++i) {
            mat.m[i][i] = Fix16::from_int(1);
        }
        return mat;
    }
};

constexpr Matrix4x4 mat_mul(const Matrix4x4& a, const Matrix4x4& b) {
    Matrix4x4 result{};
    for (int i = 0; i < 4; ++i) {
        for (int j = 0; j < 4; ++j) {
            for (int k = 0; k < 4; ++k) {
                Fix16 prod = fix16_mul(a.m[i][k], b.m[k][j]);
                result.m[i][j] = fix16_add(result.m[i][j], prod);
            }
        }
    }
    return result;
}

constexpr Point3D mat_dot_mul(const Matrix4x4& mat, const Point3D& pt) {
    Fix16 x = fix16_add(fix16_add(fix16_mul(mat.m[0][0], pt.x), fix16_mul(mat.m[0][1], pt.y)),
                        fix16_add(fix16_mul(mat.m[0][2], pt.z), mat.m[0][3]));

    Fix16 y = fix16_add(fix16_add(fix16_mul(mat.m[1][0], pt.x), fix16_mul(mat.m[1][1], pt.y)),
                        fix16_add(fix16_mul(mat.m[1][2], pt.z), mat.m[1][3]));

    Fix16 z = fix16_add(fix16_add(fix16_mul(mat.m[2][0], pt.x), fix16_mul(mat.m[2][1], pt.y)),
                        fix16_add(fix16_mul(mat.m[2][2], pt.z), mat.m[2][3]));

    Fix16 w = fix16_add(fix16_add(fix16_mul(mat.m[3][0], pt.x), fix16_mul(mat.m[3][1], pt.y)),
                        fix16_add(fix16_mul(mat.m[3][2], pt.z), mat.m[3][3]));

    if (w.value != 0 && w.value != Fix16::from_int(1).value) {
        x = fix16_div(x, w);
        y = fix16_div(y, w);
        z = fix16_div(z, w);
    }

    return {x, y, z};
}

constexpr Matrix4x4 rot_x(int deg) {
    Matrix4x4 mat = Matrix4x4::identity();
    Fix16 c = fix16_cos(deg);
    Fix16 s = fix16_sin(deg);
    mat.m[1][1] = c;
    mat.m[1][2] = Fix16{-s.value};
    mat.m[2][1] = s;
    mat.m[2][2] = c;
    return mat;
}

constexpr Matrix4x4 rot_y(int deg) {
    Matrix4x4 mat = Matrix4x4::identity();
    Fix16 c = fix16_cos(deg);
    Fix16 s = fix16_sin(deg);
    mat.m[0][0] = c;
    mat.m[0][2] = s;
    mat.m[2][0] = Fix16{-s.value};
    mat.m[2][2] = c;
    return mat;
}

constexpr Matrix4x4 rot_z(int deg) {
    Matrix4x4 mat = Matrix4x4::identity();
    Fix16 c = fix16_cos(deg);
    Fix16 s = fix16_sin(deg);
    mat.m[0][0] = c;
    mat.m[0][1] = Fix16{-s.value};
    mat.m[1][0] = s;
    mat.m[1][1] = c;
    return mat;
}

constexpr Matrix4x4 create_transform_matrix(
    Fix16 tx, Fix16 ty, Fix16 tz,
    int rx_deg, int ry_deg, int rz_deg,
    Fix16 sx, Fix16 sy, Fix16 sz
) {
    Matrix4x4 scale = Matrix4x4::identity();
    scale.m[0][0] = sx;
    scale.m[1][1] = sy;
    scale.m[2][2] = sz;

    Matrix4x4 translation = Matrix4x4::identity();
    translation.m[0][3] = tx;
    translation.m[1][3] = ty;
    translation.m[2][3] = tz;

    Matrix4x4 rx = rot_x(rx_deg);
    Matrix4x4 ry = rot_y(ry_deg);
    Matrix4x4 rz = rot_z(rz_deg);

    Matrix4x4 rotation = mat_mul(rz, mat_mul(ry, rx));
    Matrix4x4 trans_rot = mat_mul(translation, rotation);

    return mat_mul(trans_rot, scale);
}

Point2D project(const Point3D& pt, int screen_width, int screen_height, Fix16 fov_distance) {
    Fix16 z = (pt.z.value == 0) ? Fix16{1} : pt.z;

    Fix16 proj_x = fix16_add(fix16_div(fix16_mul(pt.x, fov_distance), z), Fix16::from_int(screen_width / 2));
    Fix16 proj_y = fix16_add(Fix16{-fix16_div(fix16_mul(pt.y, fov_distance), z).value}, Fix16::from_int(screen_height / 2));

    return {proj_x, proj_y};
}


//==============================================================
// MAT4 MUL TEST DATA
//==============================================================

std::vector<Matrix4x4> MAT4_MUL_A =
{
    // Case 0
    {
        {{
            { Fix16::from_int(1),  Fix16::from_int(2),  Fix16::from_int(3),  Fix16::from_int(4) },
            { Fix16::from_int(5),  Fix16::from_int(6),  Fix16::from_int(7),  Fix16::from_int(8) },
            { Fix16::from_int(9),  Fix16::from_int(10), Fix16::from_int(11), Fix16::from_int(12) },
            { Fix16::from_int(13), Fix16::from_int(14), Fix16::from_int(15), Fix16::from_int(16) }
        }}
    },

    // Case 1
    {
        {{
            { Fix16::from_int(1),  Fix16::from_int(2),  Fix16::from_int(-1), Fix16::from_int(3) },
            { Fix16::from_int(0),  Fix16::from_int(-2), Fix16::from_int(4),  Fix16::from_int(1) },
            { Fix16::from_int(5),  Fix16::from_int(0), Fix16::from_int(2),  Fix16::from_int(-3) },
            { Fix16::from_int(-1), Fix16::from_int(3), Fix16::from_int(0), Fix16::from_int(2) }
        }}
    },

    // Case 2
    {
        {{
            { Fix16::from_float(1.5f),  Fix16::from_float(-0.5f),  Fix16::from_float(2.0f),  Fix16::from_float(0.25f) },
            { Fix16::from_float(-2.0f), Fix16::from_float(1.25f),  Fix16::from_float(0.5f),  Fix16::from_float(-1.0f) },
            { Fix16::from_float(0.75f), Fix16::from_float(-2.25f), Fix16::from_float(1.5f),  Fix16::from_float(0.0f) },
            { Fix16::from_float(-1.0f), Fix16::from_float(0.5f),  Fix16::from_float(-0.25f), Fix16::from_float(2.0f) }
        }}
    }
};

std::vector<Matrix4x4> MAT4_MUL_B =
{
    // Case 0
    {
        {{
            { Fix16::from_int(16), Fix16::from_int(15), Fix16::from_int(14), Fix16::from_int(13) },
            { Fix16::from_int(12), Fix16::from_int(11), Fix16::from_int(10), Fix16::from_int(9) },
            { Fix16::from_int(8),  Fix16::from_int(7),  Fix16::from_int(6),  Fix16::from_int(5) },
            { Fix16::from_int(4),  Fix16::from_int(3),  Fix16::from_int(2),  Fix16::from_int(1) }
        }}
    },

    // Case 1
    {
        {{
            { Fix16::from_int(2),  Fix16::from_int(-1), Fix16::from_int(3),  Fix16::from_int(0) },
            { Fix16::from_int(4),  Fix16::from_int(2), Fix16::from_int(-2), Fix16::from_int(1) },
            { Fix16::from_int(0),  Fix16::from_int(5), Fix16::from_int(1), Fix16::from_int(-4) },
            { Fix16::from_int(-3), Fix16::from_int(0), Fix16::from_int(2), Fix16::from_int(2) }
        }}
    },

    // Case 2
    {
        {{
            { Fix16::from_float(0.5f),  Fix16::from_float(2.0f),   Fix16::from_float(-1.0f), Fix16::from_float(0.0f) },
            { Fix16::from_float(1.5f),  Fix16::from_float(-0.25f), Fix16::from_float(2.0f),  Fix16::from_float(0.5f) },
            { Fix16::from_float(-2.0f), Fix16::from_float(1.0f),  Fix16::from_float(0.75f),  Fix16::from_float(-1.5f) },
            { Fix16::from_float(0.25f), Fix16::from_float(0.5f),  Fix16::from_float(1.0f),  Fix16::from_float(1.25f) }
        }}
    }
};

std::vector<Matrix4x4> MAT4_MUL_EXPECTED =
{
    // Case 0
    {
        {{
            { Fix16::from_int(80),  Fix16::from_int(70),  Fix16::from_int(60),  Fix16::from_int(50) },
            { Fix16::from_int(240), Fix16::from_int(214), Fix16::from_int(188), Fix16::from_int(162) },
            { Fix16::from_int(400), Fix16::from_int(358), Fix16::from_int(316), Fix16::from_int(274) },
            { Fix16::from_int(560), Fix16::from_int(502), Fix16::from_int(444), Fix16::from_int(386) }
        }}
    },

    // Case 1
    {
        {{
            { Fix16::from_int(1),   Fix16::from_int(-2),  Fix16::from_int(4),   Fix16::from_int(12) },
            { Fix16::from_int(-11), Fix16::from_int(16),  Fix16::from_int(10),  Fix16::from_int(-16) },
            { Fix16::from_int(19),  Fix16::from_int(5),   Fix16::from_int(11),  Fix16::from_int(-14) },
            { Fix16::from_int(4),   Fix16::from_int(7),   Fix16::from_int(-5),  Fix16::from_int(7) }
        }}
    },

    // Case 2
    {
        {{
            { Fix16::from_float(-3.9375f), Fix16::from_float(5.25f),    Fix16::from_float(-0.75f),  Fix16::from_float(-2.9375f) },
            { Fix16::from_float(-0.375f),   Fix16::from_float(-4.3125f), Fix16::from_float(3.875f),  Fix16::from_float(-1.375f) },
            { Fix16::from_float(-6.0f),     Fix16::from_float(3.5625f),  Fix16::from_float(-4.125f), Fix16::from_float(-3.375f) },
            { Fix16::from_float(1.25f),     Fix16::from_float(-1.375f),  Fix16::from_float(3.8125f), Fix16::from_float(3.125f) }
        }}
    }
};

int TestProjection()
{
    int screen_width = 800;
    int screen_height = 600;

    std::vector<Point3D> points = {
        {Fix16::from_int(-1), Fix16::from_int( 1), Fix16::from_int(0)},
        {Fix16::from_int( 1), Fix16::from_int( 1), Fix16::from_int(0)},
        {Fix16::from_int( 1), Fix16::from_int(-1), Fix16::from_int(0)},
        {Fix16::from_int(-1), Fix16::from_int(-1), Fix16::from_int(0)}
    };

    constexpr Fix16 SCALE_2_0 = Fix16::from_int(2); // 0x00020000
    constexpr Fix16 TZ_6_0    = Fix16::from_int(6); // 0x00060000

    constexpr Matrix4x4 master = create_transform_matrix(
        Fix16::from_int(0), Fix16::from_int(0), TZ_6_0,
        0, 45, 0,
        SCALE_2_0, SCALE_2_0, SCALE_2_0
    );

    Fix16 fov = Fix16::from_int(500);

    std::cout << "Q16.16 Projection (scale = 2.0, tz = 6.0):\n";
    for (size_t i = 0; i < points.size(); ++i) {
        Point3D transformed_pt = mat_dot_mul(master, points[i]);
        Point2D screen_pt = project(transformed_pt, screen_width, screen_height, fov);

        std::cout << "Point " << i << " -> Screen: ("
                  << screen_pt.x.to_int() << ", " << screen_pt.y.to_int()
                  << ") [float approx: " << screen_pt.x.to_float()
                  << ", " << screen_pt.y.to_float() << "]\n";
    }
    return 0;
}

int Test_TestData()
{
    for (auto tst = 0; tst < 3; ++tst) {
        auto mat = mat_mul(MAT4_MUL_A[tst], MAT4_MUL_B[tst]); 
        
        std::cout << "Actual\n                      Expected\n";
        for (auto row = 0; row < 3; ++row) {

            for (auto col = 0; col < 4; ++col) {
                std::cout <<
                    std::format(" {0:4.3} ", mat.m[row][col].to_float());
            }
            
            std::cout << "    ";

            for (auto col = 0; col < 4; ++col) {
                std::cout <<
                    std::format(" {0:4.3} ", MAT4_MUL_EXPECTED[tst].m[row][col].to_float());
            }
            
            std::cout << "\n";
        }
        
        std::cout << "\n";
        std::cout << "\n";
        
    }
    return 0;
}

int main() {

    return TestProjection();
}
