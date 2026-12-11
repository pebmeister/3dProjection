
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <string_view>
#include <vector>

//============================================================================
// FIX16
// Signed 16.16 fixed-point arithmetic.
//
// Representation:
//   bits  0-15 : fractional
//   bits 16-31 : integer
//
// Matches the assembly's little-endian representation:
//   .word $FRAC, $INT
//============================================================================

class Fix16
{
public:
    static constexpr int FRACTION_BITS = 16;
    static constexpr int64_t ONE = 65536;

    int32_t value = 0;

    constexpr Fix16() = default;

    explicit constexpr Fix16(int32_t raw)
        : value(raw)
    {
    }

    static constexpr Fix16 from_raw(int32_t raw)
    {
        return Fix16(raw);
    }

    static constexpr Fix16 from_int(int32_t number)
    {
        return Fix16(static_cast<int32_t>(
            static_cast<int64_t>(number) * ONE));
    }

    static Fix16 from_float(double number)
    {
        const double scaled = std::round(number * ONE);

        if (!std::isfinite(scaled) ||
            scaled < std::numeric_limits<int32_t>::min() ||
            scaled > std::numeric_limits<int32_t>::max())
        {
            throw std::out_of_range("FIX16 value is out of range");
        }

        return Fix16(static_cast<int32_t>(scaled));
    }

    constexpr double to_double() const
    {
        return static_cast<double>(value) / ONE;
    }

    constexpr int32_t to_int() const
    {
        return value / static_cast<int32_t>(ONE);
    }

    static constexpr Fix16 from_wrapped(uint32_t raw)
    {
        return Fix16(std::bit_cast<int32_t>(raw));
    }

    // Addition
    constexpr Fix16 operator+(Fix16 other) const
    {
        return from_wrapped(
            static_cast<uint32_t>(value) +
            static_cast<uint32_t>(other.value));
    }

    // Subtraction
    constexpr Fix16 operator-(Fix16 other) const
    {
        return from_wrapped(
            static_cast<uint32_t>(value) -
            static_cast<uint32_t>(other.value));
    }

    // Negation
    constexpr Fix16 operator-() const
    {
        return from_wrapped(
            0u - static_cast<uint32_t>(value));
    }

    // Multiplication
    //
    // Multiply magnitudes, shift right 16, then apply the sign.
    // This follows the magnitude-based approach used by the
    // assembly fixed-point multiplication routine.
    constexpr Fix16 operator*(Fix16 other) const
    {
        const bool negative =
            (value < 0) != (other.value < 0);

        const uint64_t a =
            value < 0
                ? static_cast<uint64_t>(-static_cast<int64_t>(value))
                : static_cast<uint64_t>(value);

        const uint64_t b =
            other.value < 0
                ? static_cast<uint64_t>(-static_cast<int64_t>(other.value))
                : static_cast<uint64_t>(other.value);

        const uint64_t product = (a * b) >> FRACTION_BITS;

        const uint32_t result = static_cast<uint32_t>(product);

        return from_wrapped(
            negative ? 0u - result : result);
    }

    // Division
    constexpr Fix16 operator/(Fix16 other) const
    {
        if (other.value == 0)
            return Fix16(0);

        const bool negative =
            (value < 0) != (other.value < 0);

        const uint64_t a =
            value < 0
                ? static_cast<uint64_t>(-static_cast<int64_t>(value))
                : static_cast<uint64_t>(value);

        const uint64_t b =
            other.value < 0
                ? static_cast<uint64_t>(-static_cast<int64_t>(other.value))
                : static_cast<uint64_t>(other.value);

        const uint64_t quotient = (a << FRACTION_BITS) / b;

        const uint32_t result = static_cast<uint32_t>(quotient);

        return from_wrapped(
            negative ? 0u - result : result);
    }

    constexpr Fix16& operator+=(Fix16 other)
    {
        *this = *this + other;
        return *this;
    }

    constexpr Fix16& operator-=(Fix16 other)
    {
        *this = *this - other;
        return *this;
    }

    constexpr Fix16& operator*=(Fix16 other)
    {
        *this = *this * other;
        return *this;
    }

    constexpr Fix16& operator/=(Fix16 other)
    {
        *this = *this / other;
        return *this;
    }
    
    // Comparison operators
    constexpr bool operator==(Fix16 other) const
    {
        return value == other.value;
    }

    constexpr bool operator!=(Fix16 other) const
    {
        return value != other.value;
    }

    constexpr bool operator<(Fix16 other) const
    {
        return value < other.value;
    }

    constexpr bool operator>(Fix16 other) const
    {
        return value > other.value;
    }

    constexpr bool operator<=(Fix16 other) const
    {
        return value <= other.value;
    }

    constexpr bool operator>=(Fix16 other) const
    {
        return value >= other.value;
    }    
};

std::ostream& operator<<(std::ostream& os, Fix16 value)
{
    os << std::fixed << std::setprecision(5)
       << value.to_double();

    return os;
}

//============================================================================
// SINE TABLE
//
// Exact values from sin.asm.
//
// The original table contains 256 entries. The first quarter-wave
// (0..64) is sufficient to reconstruct all 256 entries by symmetry.
//
// Angle convention:
//   0   =   0 degrees
//   64  =  90 degrees
//   128 = 180 degrees
//   192 = 270 degrees
//============================================================================

static constexpr std::array<uint32_t, 65> SineQuarterTable =
{
    0x00000000, // 0
    0x00000648, // 1
    0x00000C90, // 2
    0x000012D5, // 3
    0x00001918, // 4
    0x00001F56, // 5
    0x00002590, // 6
    0x00002BC4, // 7
    0x000031F1, // 8
    0x00003817, // 9
    0x00003E34, // 10
    0x00004447, // 11
    0x00004A50, // 12
    0x0000504D, // 13
    0x0000563E, // 14
    0x00005C22, // 15
    0x000061F8, // 16
    0x000067BE, // 17
    0x00006D74, // 18
    0x0000731A, // 19
    0x000078AD, // 20
    0x00007E2F, // 21
    0x0000839C, // 22
    0x000088F6, // 23
    0x00008E3A, // 24
    0x00009368, // 25
    0x00009880, // 26
    0x00009D80, // 27
    0x0000A268, // 28
    0x0000A736, // 29
    0x0000ABEB, // 30
    0x0000B086, // 31
    0x0000B505, // 32
    0x0000B968, // 33
    0x0000BDAF, // 34
    0x0000C1D8, // 35
    0x0000C5E4, // 36
    0x0000C9D1, // 37
    0x0000CD9F, // 38
    0x0000D14D, // 39
    0x0000D4DB, // 40
    0x0000D848, // 41
    0x0000DB94, // 42
    0x0000DEBE, // 43
    0x0000E1C6, // 44
    0x0000E4AA, // 45
    0x0000E76C, // 46
    0x0000EA0A, // 47
    0x0000EC83, // 48
    0x0000EED9, // 49
    0x0000F109, // 50
    0x0000F314, // 51
    0x0000F4FA, // 52
    0x0000F6BA, // 53
    0x0000F854, // 54
    0x0000F9C8, // 55
    0x0000FB15, // 56
    0x0000FC3B, // 57
    0x0000FD3B, // 58
    0x0000FE13, // 59
    0x0000FEC4, // 60
    0x0000FF4E, // 61
    0x0000FFB1, // 62
    0x0000FFEC, // 63
    0x00010000  // 64
};

static const std::array<Fix16, 256>& GetSineTable()
{
    static const std::array<Fix16, 256> table = []
    {
        std::array<Fix16, 256> result{};

        for (int angle = 0; angle < 256; ++angle)
        {
            uint32_t raw = 0;

            if (angle <= 64)
            {
                raw = SineQuarterTable[angle];
            }
            else if (angle <= 128)
            {
                raw = SineQuarterTable[128 - angle];
            }
            else if (angle <= 192)
            {
                raw = 0u - SineQuarterTable[angle - 128];
            }
            else
            {
                raw = 0u - SineQuarterTable[256 - angle];
            }

            result[angle] = Fix16::from_wrapped(raw);
        }

        return result;
    }();

    return table;
}

//============================================================================
// GET_SINE / GET_COSINE
//============================================================================

static Fix16 GET_SINE(uint8_t angle)
{
    return GetSineTable()[angle];
}

static Fix16 GET_COSINE(uint8_t angle)
{
    // Cosine is sine shifted by 90 degrees.
    // uint8_t provides the required 0..255 wrap.
    return GET_SINE(static_cast<uint8_t>(angle + 64));
}

//============================================================================
// VECTOR TYPES
//============================================================================

struct Vec3
{
    Fix16 x;
    Fix16 y;
    Fix16 z;
};

struct Vec4
{
    Fix16 x;
    Fix16 y;
    Fix16 z;
    Fix16 w;
};

//============================================================================
// MATRIX4
//
// 4x4 row-major matrix.
// Vectors are treated as column vectors.
//============================================================================

struct Matrix4
{
    std::array<Fix16, 16> m{};

    Fix16& at(int row, int col)
    {
        return m[row * 4 + col];
    }

    const Fix16& at(int row, int col) const
    {
        return m[row * 4 + col];
    }

    static Matrix4 identity()
    {
        Matrix4 result{};

        result.at(0, 0) = Fix16::from_int(1);
        result.at(1, 1) = Fix16::from_int(1);
        result.at(2, 2) = Fix16::from_int(1);
        result.at(3, 3) = Fix16::from_int(1);

        return result;
    }
};

//============================================================================
// MAT4_MUL
//
// C = A * B
//
// Destination must not overlap either input in the assembly version.
// This implementation uses a temporary result for the same behaviour.
//============================================================================

static Matrix4 MAT4_MUL(const Matrix4& A, const Matrix4& B)
{
    Matrix4 C{};

    for (int row = 0; row < 4; ++row)
    {
        for (int col = 0; col < 4; ++col)
        {
            Fix16 sum{};

            for (int k = 0; k < 4; ++k)
            {
                sum += A.at(row, k) * B.at(k, col);
            }

            C.at(row, col) = sum;
        }
    }

    return C;
}

//============================================================================
// VEC3_MAT4_MUL
//
// Transform a 3D position using a 4x4 matrix.
//============================================================================

static Vec3 VEC3_MAT4_MUL(const Vec3& v, const Matrix4& M)
{
    Vec4 result{};

    const Fix16 w = Fix16::from_int(1);

    result.x =
        M.at(0, 0) * v.x +
        M.at(0, 1) * v.y +
        M.at(0, 2) * v.z +
        M.at(0, 3) * w;

    result.y =
        M.at(1, 0) * v.x +
        M.at(1, 1) * v.y +
        M.at(1, 2) * v.z +
        M.at(1, 3) * w;

    result.z =
        M.at(2, 0) * v.x +
        M.at(2, 1) * v.y +
        M.at(2, 2) * v.z +
        M.at(2, 3) * w;

    result.w =
        M.at(3, 0) * v.x +
        M.at(3, 1) * v.y +
        M.at(3, 2) * v.z +
        M.at(3, 3) * w;

    if (result.w.value != 0 &&
        result.w.value != Fix16::from_int(1).value)
    {
        result.x /= result.w;
        result.y /= result.w;
        result.z /= result.w;
    }

    return { result.x, result.y, result.z };
}

//============================================================================
// ROTATION MATRIX ROUTINES
//
// These follow the corresponding routines in rot.asm.
//============================================================================

static Matrix4 ROTATION_X(uint8_t angle)
{
    const Fix16 sine = GET_SINE(angle);
    const Fix16 cosine = GET_COSINE(angle);
    const Fix16 negativeSine = -sine;

    Matrix4 M{};

    M.at(0, 0) = Fix16::from_int(1);
    M.at(1, 1) = cosine;
    M.at(1, 2) = negativeSine;
    M.at(2, 1) = sine;
    M.at(2, 2) = cosine;
    M.at(3, 3) = Fix16::from_int(1);

    return M;
}

static Matrix4 ROTATION_Y(uint8_t angle)
{
    const Fix16 sine = GET_SINE(angle);
    const Fix16 cosine = GET_COSINE(angle);
    const Fix16 negativeSine = -sine;

    Matrix4 M{};

    M.at(0, 0) = cosine;
    M.at(0, 2) = sine;
    M.at(1, 1) = Fix16::from_int(1);
    M.at(2, 0) = negativeSine;
    M.at(2, 2) = cosine;
    M.at(3, 3) = Fix16::from_int(1);

    return M;
}

static Matrix4 ROTATION_Z(uint8_t angle)
{
    const Fix16 sine = GET_SINE(angle);
    const Fix16 cosine = GET_COSINE(angle);
    const Fix16 negativeSine = -sine;

    Matrix4 M{};

    M.at(0, 0) = cosine;
    M.at(0, 1) = negativeSine;
    M.at(1, 0) = sine;
    M.at(1, 1) = cosine;
    M.at(2, 2) = Fix16::from_int(1);
    M.at(3, 3) = Fix16::from_int(1);

    return M;
}

//============================================================================
// CONFIGURATION
//============================================================================

struct RenderConfig
{
    int screen_width = 320;
    int screen_height = 200;

    Fix16 fov = Fix16::from_int(500);

    Fix16 near_plane = Fix16::from_int(1);
    Fix16 far_plane = Fix16::from_int(100);
};

struct TransformConfig
{
    Fix16 tx = Fix16::from_int(0);
    Fix16 ty = Fix16::from_int(0);
    Fix16 tz = Fix16::from_int(7);

    uint8_t rx = 0;
    uint8_t ry = 0;
    uint8_t rz = 0;

    Fix16 sx = Fix16::from_int(1);
    Fix16 sy = Fix16::from_int(1);
    Fix16 sz = Fix16::from_int(1);
};

//============================================================================
// MODEL
//============================================================================

struct Face
{
    std::vector<int> indices;
};

struct Model
{
    std::vector<Vec3> vertices;
    std::vector<Face> faces;
};

//============================================================================
// SCALE MATRIX
//============================================================================

static Matrix4 CREATE_SCALE_MATRIX(
    Fix16 sx,
    Fix16 sy,
    Fix16 sz)
{
    Matrix4 M{};

    M.at(0, 0) = sx;
    M.at(1, 1) = sy;
    M.at(2, 2) = sz;
    M.at(3, 3) = Fix16::from_int(1);

    return M;
}

//============================================================================
// TRANSLATION MATRIX
//============================================================================

static Matrix4 CREATE_TRANSLATION_MATRIX(
    Fix16 tx,
    Fix16 ty,
    Fix16 tz)
{
    Matrix4 M = Matrix4::identity();

    M.at(0, 3) = tx;
    M.at(1, 3) = ty;
    M.at(2, 3) = tz;

    return M;
}

//============================================================================
// CREATE_TRANSFORM_MATRIX
//
// Rotation order:
//   Rz * Ry * Rx
//
// Complete transform:
//   Translation * Rotation * Scale
//
// A vertex therefore experiences:
//   Scale -> X rotation -> Y rotation -> Z rotation -> Translation
//============================================================================

static Matrix4 CREATE_TRANSFORM_MATRIX(
    const TransformConfig& config)
{
    const Matrix4 ROT_X = ROTATION_X(config.rx);
    const Matrix4 ROT_Y = ROTATION_Y(config.ry);
    const Matrix4 ROT_Z = ROTATION_Z(config.rz);

    const Matrix4 ROT_YX = MAT4_MUL(ROT_Y, ROT_X);
    const Matrix4 ROTATION = MAT4_MUL(ROT_Z, ROT_YX);

    const Matrix4 SCALE = CREATE_SCALE_MATRIX(
        config.sx,
        config.sy,
        config.sz);

    const Matrix4 TRANSLATION = CREATE_TRANSLATION_MATRIX(
        config.tx,
        config.ty,
        config.tz);

    const Matrix4 ROT_SCALE = MAT4_MUL(ROTATION, SCALE);

    return MAT4_MUL(TRANSLATION, ROT_SCALE);
}

//============================================================================
// PROJECTION
//
// This is a direct perspective projection rather than a 4x4 projection
// matrix. It uses the current renderer's positive-Z-forward convention.
//
// screen_x = centre_x + fov * x / z
// screen_y = centre_y - fov * y / z
//============================================================================

struct ProjectedVertex
{
    Fix16 x;
    Fix16 y;
    Fix16 z;

    bool visible = false;
};

static ProjectedVertex PROJECT_VERTEX(
    const Vec3& vertex,
    const RenderConfig& config)
{
    ProjectedVertex result{};

    result.z = vertex.z;

    if (vertex.z < config.near_plane ||
        vertex.z > config.far_plane)
    {
        return result;
    }

    if (vertex.z.value == 0)
        return result;

    const Fix16 halfWidth =
        Fix16::from_float(config.screen_width / 2.0);

    const Fix16 halfHeight =
        Fix16::from_float(config.screen_height / 2.0);

    const Fix16 projectedX =
        (config.fov * vertex.x) / vertex.z;

    const Fix16 projectedY =
        (config.fov * vertex.y) / vertex.z;

    result.x = halfWidth + projectedX;
    result.y = halfHeight - projectedY;

    result.visible =
        result.x >= Fix16::from_int(0) &&
        result.x < Fix16::from_int(config.screen_width) &&
        result.y >= Fix16::from_int(0) &&
        result.y < Fix16::from_int(config.screen_height);

    return result;
}

//============================================================================
// TRANSFORM AND PROJECT MODEL
//============================================================================

static std::vector<ProjectedVertex> TRANSFORM_AND_PROJECT(
    const Model& model,
    const TransformConfig& transform,
    const RenderConfig& render)
{
    const Matrix4 MODEL_MATRIX =
        CREATE_TRANSFORM_MATRIX(transform);

    std::vector<ProjectedVertex> result;

    result.reserve(model.vertices.size());

    for (const Vec3& vertex : model.vertices)
    {
        const Vec3 transformed =
            VEC3_MAT4_MUL(vertex, MODEL_MATRIX);

        result.push_back(
            PROJECT_VERTEX(transformed, render));
    }

    return result;
}

//============================================================================
// CUBE MODEL
//
// Cube dimensions: -1 to +1 on each axis.
//============================================================================

static Model CREATE_CUBE_MODEL()
{
    Model cube{};

    cube.vertices =
    {
        { Fix16::from_int(-1), Fix16::from_int(-1), Fix16::from_int(-1) },
        { Fix16::from_int( 1), Fix16::from_int(-1), Fix16::from_int(-1) },
        { Fix16::from_int( 1), Fix16::from_int( 1), Fix16::from_int(-1) },
        { Fix16::from_int(-1), Fix16::from_int( 1), Fix16::from_int(-1) },

        { Fix16::from_int(-1), Fix16::from_int(-1), Fix16::from_int( 1) },
        { Fix16::from_int( 1), Fix16::from_int(-1), Fix16::from_int( 1) },
        { Fix16::from_int( 1), Fix16::from_int( 1), Fix16::from_int( 1) },
        { Fix16::from_int(-1), Fix16::from_int( 1), Fix16::from_int( 1) }
    };

    cube.faces =
    {
        { { 0, 3, 2, 1 } },
        { { 4, 5, 6, 7 } },
        { { 0, 1, 5, 4 } },
        { { 3, 7, 6, 2 } },
        { { 0, 4, 7, 3 } },
        { { 1, 2, 6, 5 } }
    };

    return cube;
}

//============================================================================
// MATRIX DEBUG OUTPUT
//============================================================================

static void PRINT_MATRIX(
    std::string_view name,
    const Matrix4& M)
{
    std::cout << "\n" << name << "\n";

    for (int row = 0; row < 4; ++row)
    {
        for (int col = 0; col < 4; ++col)
        {
            std::cout << std::setw(12)
                      << M.at(row, col);
        }

        std::cout << '\n';
    }
}

//============================================================================
// CONFIGURATION OUTPUT
//============================================================================

static void PRINT_CONFIG(
    const RenderConfig& render,
    const TransformConfig& transform)
{
    std::cout << "\nRender configuration\n";
    std::cout << "--------------------\n";

    std::cout << "Screen width : " << render.screen_width << '\n';
    std::cout << "Screen height: " << render.screen_height << '\n';
    std::cout << "FOV          : " << render.fov << '\n';
    std::cout << "Near plane   : " << render.near_plane << '\n';
    std::cout << "Far plane    : " << render.far_plane << '\n';

    std::cout << "\nTransform configuration\n";
    std::cout << "-----------------------\n";

    std::cout << "Translation X: " << transform.tx << '\n';
    std::cout << "Translation Y: " << transform.ty << '\n';
    std::cout << "Translation Z: " << transform.tz << '\n';

    std::cout << "Rotation X   : "
              << static_cast<int>(transform.rx) << '\n';

    std::cout << "Rotation Y   : "
              << static_cast<int>(transform.ry) << '\n';

    std::cout << "Rotation Z   : "
              << static_cast<int>(transform.rz) << '\n';

    std::cout << "Scale X      : " << transform.sx << '\n';
    std::cout << "Scale Y      : " << transform.sy << '\n';
    std::cout << "Scale Z      : " << transform.sz << '\n';
}

//============================================================================
// COMMAND-LINE PARSING
//============================================================================

enum class ParseResult
{
    Success,
    Help,
    Error
};

static void PRINT_USAGE(const char* program)
{
    std::cout
        << "\nUsage:\n"
        << "  " << program << " [options]\n\n"

        << "Render options:\n"
        << "  --width  <number>    Screen width (default: 320)\n"
        << "  --height <number>    Screen height (default: 200)\n"
        << "  --fov    <number>    Field of view (default: 500)\n"
        << "  --near   <number>    Near plane (default: 1)\n"
        << "  --far    <number>    Far plane (default: 100)\n\n"

        << "Translation options:\n"
        << "  --tx <number>        Translation X (default: 0)\n"
        << "  --ty <number>        Translation Y (default: 0)\n"
        << "  --tz <number>        Translation Z (default: 7)\n\n"

        << "Rotation options:\n"
        << "  --rx <0..255>        Rotation X (default: 0)\n"
        << "  --ry <0..255>        Rotation Y (default: 0)\n"
        << "  --rz <0..255>        Rotation Z (default: 0)\n\n"

        << "Scale options:\n"
        << "  --sx <number>        Scale X (default: 1)\n"
        << "  --sy <number>        Scale Y (default: 1)\n"
        << "  --sz <number>        Scale Z (default: 1)\n\n"

        << "Other options:\n"
        << "  --help               Display this help\n\n"

        << "Angles use the assembly's 8-bit convention:\n"
        << "    0   =   0 degrees\n"
        << "    64  =  90 degrees\n"
        << "    128 = 180 degrees\n"
        << "    192 = 270 degrees\n\n"

        << "Examples:\n"
        << "  " << program << " --ry 32\n"
        << "  " << program << " --rx 64 --ry 32 --tz 8\n"
        << "  " << program << " --sx 2 --sy 2 --sz 2\n"
        << "  " << program << " --tx 0.5 --ty -0.5 --tz 7\n\n";
}

static bool PARSE_DOUBLE(
    std::string_view text,
    double& result)
{
    if (text.empty())
        return false;

    std::string value(text);

    char* end = nullptr;

    result = std::strtod(value.c_str(), &end);

    return end != value.c_str() &&
           *end == '\0' &&
           std::isfinite(result);
}

static bool PARSE_INTEGER(
    std::string_view text,
    int& result)
{
    double number = 0.0;

    if (!PARSE_DOUBLE(text, number))
        return false;

    if (std::trunc(number) != number)
        return false;

    if (number < std::numeric_limits<int>::min() ||
        number > std::numeric_limits<int>::max())
    {
        return false;
    }

    result = static_cast<int>(number);

    return true;
}

static ParseResult PARSE_ARGUMENTS(
    int argc,
    char* argv[],
    RenderConfig& render,
    TransformConfig& transform)
{
    for (int i = 1; i < argc; ++i)
    {
        std::string_view argument(argv[i]);

        if (argument == "--help" || argument == "-h")
        {
            return ParseResult::Help;
        }

        // Support both:
        //   --width 320
        //   --width=320

        std::string_view option = argument;
        std::string_view value;

        const size_t equals = argument.find('=');

        if (equals != std::string_view::npos)
        {
            option = argument.substr(0, equals);
            value = argument.substr(equals + 1);
        }
        else
        {
            if (i + 1 >= argc)
            {
                std::cerr
                    << "Missing value for option: "
                    << option << '\n';

                return ParseResult::Error;
            }

            value = argv[++i];
        }

        double number = 0.0;

        if (!PARSE_DOUBLE(value, number))
        {
            std::cerr
                << "Invalid numeric value for "
                << option << ": " << value << '\n';

            return ParseResult::Error;
        }

        if (option == "--width")
        {
            int v;

            if (!PARSE_INTEGER(value, v) || v <= 0)
            {
                std::cerr << "Invalid screen width\n";
                return ParseResult::Error;
            }

            render.screen_width = v;
        }
        else if (option == "--height")
        {
            int v;

            if (!PARSE_INTEGER(value, v) || v <= 0)
            {
                std::cerr << "Invalid screen height\n";
                return ParseResult::Error;
            }

            render.screen_height = v;
        }
        else if (option == "--fov")
        {
            if (number <= 0)
            {
                std::cerr << "FOV must be greater than zero\n";
                return ParseResult::Error;
            }

            try
            {
                render.fov = Fix16::from_float(number);
            }
            catch (const std::out_of_range&)
            {
                std::cerr << "FOV is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--near")
        {
            try
            {
                render.near_plane = Fix16::from_float(number);
            }
            catch (const std::out_of_range&)
            {
                std::cerr << "Near plane is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--far")
        {
            try
            {
                render.far_plane = Fix16::from_float(number);
            }
            catch (const std::out_of_range&)
            {
                std::cerr << "Far plane is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--tx")
        {
            try { transform.tx = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "TX is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--ty")
        {
            try { transform.ty = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "TY is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--tz")
        {
            try { transform.tz = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "TZ is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--rx" ||
                 option == "--ry" ||
                 option == "--rz")
        {
            int angle;

            if (!PARSE_INTEGER(value, angle) ||
                angle < 0 ||
                angle > 255)
            {
                std::cerr
                    << "Rotation angle must be an integer from 0 to 255\n";

                return ParseResult::Error;
            }

            if (option == "--rx")
                transform.rx = static_cast<uint8_t>(angle);

            if (option == "--ry")
                transform.ry = static_cast<uint8_t>(angle);

            if (option == "--rz")
                transform.rz = static_cast<uint8_t>(angle);
        }
        else if (option == "--sx")
        {
            try { transform.sx = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "SX is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--sy")
        {
            try { transform.sy = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "SY is out of range\n";
                return ParseResult::Error;
            }
        }
        else if (option == "--sz")
        {
            try { transform.sz = Fix16::from_float(number); }
            catch (...) {
                std::cerr << "SZ is out of range\n";
                return ParseResult::Error;
            }
        }
        else
        {
            std::cerr
                << "Unknown option: " << option << '\n';

            return ParseResult::Error;
        }
    }

    if (render.near_plane.value <= 0)
    {
        std::cerr << "Near plane must be greater than zero\n";
        return ParseResult::Error;
    }

    if (render.far_plane <= render.near_plane)
    {
        std::cerr << "Far plane must be greater than near plane\n";
        return ParseResult::Error;
    }

    return ParseResult::Success;
}

//============================================================================
// MAIN
//============================================================================

int main(int argc, char* argv[])
{
    try
    {
        RenderConfig render;
        TransformConfig transform;

        const ParseResult parseResult =
            PARSE_ARGUMENTS(argc, argv, render, transform);

        if (parseResult == ParseResult::Help)
        {
            PRINT_USAGE(argv[0]);
            return 0;
        }

        if (parseResult == ParseResult::Error)
        {
            PRINT_USAGE(argv[0]);
            return 1;
        }

        // Display the effective configuration.
        PRINT_CONFIG(render, transform);

        // Create model.
        const Model cube = CREATE_CUBE_MODEL();

        // Build and display the model matrix.
        const Matrix4 MODEL_MATRIX =
            CREATE_TRANSFORM_MATRIX(transform);

        PRINT_MATRIX("MODEL MATRIX", MODEL_MATRIX);

        // Transform and project all vertices.
        const auto projected =
            TRANSFORM_AND_PROJECT(cube, transform, render);

        // Display the results.
        std::cout << "\nFinal screen coordinates\n";
        std::cout << "------------------------\n";
        std::cout << "Vertex    Screen X    Screen Y\n";

        for (size_t i = 0; i < projected.size(); ++i)
        {
            const auto& vertex = projected[i];

            std::cout
                << std::setw(4) << i
                << std::setw(13) << vertex.x
                << std::setw(13) << vertex.y
                << '\n';
        }
        
        std::cout << "\nCompleted.\n";

        return 0;
    }
    catch (const std::exception& e)
    {
        std::cerr << "\nError: " << e.what() << '\n';
        return 1;
    }
}
