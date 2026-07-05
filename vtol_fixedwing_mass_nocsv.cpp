#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <cmath>
#include <limits>
#include <cctype>

struct Vec3 {
    double x;
    double y;
    double z;
};

struct Component {
    std::string name;
    double mass; // [kg]
    Vec3 pos;    // [m], origin = FC, +x forward, +y right, +z down
};

struct Inertia {
    double Ixx, Iyy, Izz;
    double Ixy, Ixz, Iyz;
};

enum class FixedWingTailType {
    CONVENTIONAL, // 수평+수직 미익
    V_TAIL        // V-tail
};

static constexpr double PI = 3.14159265358979323846;

// ----------------------------
// 기하 파라미터 (질량 없음)
// ----------------------------
struct FixedWingParams {
    // 주익
    double wingSpan;         // 전체 스팬 [m]
    double wingChordRoot;    // 루트 시위 [m]
    double wingChordTip;     // 팁 시위 [m]
    double wingX;            // 주익 루트 LE x 위치 [m] (FC 기준)
    double wingZRoot;        // 루트 z 위치 [m]
    double wingDihedralDeg;  // 상반각 [deg]
    double wingSweepLEDeg;   // LE 스윕각 [deg], +면 뒤로 젖혀짐 (backward)
    double wingTwistRootDeg; // 참고용
    double wingTwistTipDeg;  // 참고용
    int    wingSegments;     // (지금은 안 쓰지만 남겨둠)

    // 에일러론/플랩 위치 비율 (반스팬 기준 0~1)
    double aileronInnerRatio;
    double aileronOuterRatio;
    double flapInnerRatio;
    double flapOuterRatio;

    // 꼬리
    double tailArm;      // FC에서 tail까지 x 거리 (양수) [m]
    double hTailSpan;    // 수평미익 전체 스팬 [m]
    double hTailChord;   // 수평미익 평균 시위 [m]
    double hTailZ;       // 수평미익 z 위치 [m]
    double finHeight;    // 수직미익 높이 [m]
    double finChord;     // 수직미익 평균 시위 [m]

    // V-tail
    double vTailSpan;       // V-tail 한쪽 projected span [m]
    double vTailChord;      // V-tail 시위 [m]
    double vTailZ;          // V-tail root z 위치 [m]
    double vTailAngleDeg;   // 수평면 대비 각도 [deg]

    // 동체
    double noseX;         // 노즈 끝 x [m]
    double fuselageRearX; // 동체 끝 x [m]

    // VTOL 기하
    bool   vtolEnabled;
    int    vtolMotorCount; // 4 (쿼드)
    double vtolXFront;
    double vtolXRear;
    double vtolYSpan;
    double vtolZ;

    static FixedWingParams makeDefault()
    {
        FixedWingParams p{};

        // 주익
        p.wingSpan        = 2.5;
        p.wingChordRoot   = 0.40;
        p.wingChordTip    = 0.20;
        p.wingX           = 0.10;  // 루트 LE x
        p.wingZRoot       = 0.00;
        p.wingDihedralDeg = 5.0;
        p.wingSweepLEDeg  = 0.0;   // 뒤로 15도 스윕이면 여기 15.0
        p.wingTwistRootDeg = 0.0;
        p.wingTwistTipDeg  = -3.0;
        p.wingSegments    = 8;     // 지금은 의미 없음

        p.aileronInnerRatio = 0.6;
        p.aileronOuterRatio = 0.95;
        p.flapInnerRatio    = 0.2;
        p.flapOuterRatio    = 0.6;

        // 꼬리
        p.tailArm    = 1.2;
        p.hTailSpan  = 1.0;
        p.hTailChord = 0.25;
        p.hTailZ     = 0.05;
        p.finHeight  = 0.40;
        p.finChord   = 0.30;

        // V-tail
        p.vTailSpan      = 0.8;
        p.vTailChord     = 0.25;
        p.vTailZ         = 0.05;
        p.vTailAngleDeg  = 45.0;

        // 동체
        p.noseX         = 0.8;
        p.fuselageRearX = -1.5;

        // VTOL
        p.vtolEnabled    = true;
        p.vtolMotorCount = 4;
        p.vtolXFront     = 0.20;
        p.vtolXRear      = -0.20;
        p.vtolYSpan      = 0.8;
        p.vtolZ          = 0.05;

        return p;
    }
};

// ----------------------------
// CG + 관성 계산 (질점 모델)
// ----------------------------
void computeCGAndInertia(const std::vector<Component>& comps,
                         double& totalMassOut,
                         Vec3& cgOut,
                         Inertia& Iout)
{
    double totalMass = 0.0;
    double sumMx = 0.0, sumMy = 0.0, sumMz = 0.0;

    for (const auto& c : comps) {
        if (c.mass <= 0.0) continue;
        totalMass += c.mass;
        sumMx += c.mass * c.pos.x;
        sumMy += c.mass * c.pos.y;
        sumMz += c.mass * c.pos.z;
    }

    Vec3 cg{0.0, 0.0, 0.0};
    if (totalMass > 0.0) {
        cg.x = sumMx / totalMass;
        cg.y = sumMy / totalMass;
        cg.z = sumMz / totalMass;
    }

    Inertia I{0,0,0,0,0,0};
    for (const auto& c : comps) {
        if (c.mass <= 0.0) continue;
        double m = c.mass;
        double x = c.pos.x - cg.x;
        double y = c.pos.y - cg.y;
        double z = c.pos.z - cg.z;

        I.Ixx += m * (y*y + z*z);
        I.Iyy += m * (x*x + z*z);
        I.Izz += m * (x*x + y*y);

        I.Ixy += -m * x * y;
        I.Ixz += -m * x * z;
        I.Iyz += -m * y * z;
    }

    totalMassOut = totalMass;
    cgOut = cg;
    Iout = I;
}

// ----------------------------
// 주익 MAC & AC 계산 (Sweep 포함)
// ----------------------------
bool computeWingMACAndAC(const FixedWingParams& p,
                         double& macOut,
                         double& xLE_MAC_Out,
                         double& xAC_Out)
{
    if (p.wingChordRoot <= 0.0) return false;
    double Cr = p.wingChordRoot;
    double Ct = p.wingChordTip;
    double lambda = Ct / Cr;   // 테이퍼비 Ct/Cr

    // MAC 길이 (trapezoidal)
    double MAC = (2.0 / 3.0) * Cr * (1.0 + lambda + lambda*lambda) / (1.0 + lambda);

    // MAC 스팬상 위치 yBar (full span 사용)
    double b = p.wingSpan;
    double yBar = (b / 6.0) * (1.0 + 2.0 * lambda) / (1.0 + lambda);

    // LE 스윕각 반영: x_LE(y) = x_root_LE - y * tan(Λ_LE)
    double sweepRad = p.wingSweepLEDeg * PI / 180.0;
    double xLE_MAC = p.wingX - yBar * std::tan(sweepRad);

    // AC: 0.25 MAC
    double xAC = xLE_MAC + 0.25 * MAC;

    macOut      = MAC;
    xLE_MAC_Out = xLE_MAC;
    xAC_Out     = xAC;
    return true;
}

// ----------------------------
// 기하 + 질량 (주익은 1개 질점)
// ----------------------------
void buildVTOLFixedWingHardCoded(const FixedWingParams& p,
                                 FixedWingTailType tailType,
                                 std::vector<Component>& comps)
{
    comps.clear();
    comps.reserve(128);

    const double semiSpan     = 0.5 * p.wingSpan;
    const double dihedralRad  = p.wingDihedralDeg * PI / 180.0;
    const double sweepRadLE   = p.wingSweepLEDeg * PI / 180.0;

    auto addComp = [&](const std::string& name, double mass, const Vec3& pos) {
        comps.push_back({name, mass, pos});
    };

    // ===== 공통 질량 값 =====
    double fuselageM = 1.200;
    double fcM       = 0.080;
    double batM      = 0.600;
    double gpsM      = 0.040;
    double gpsAntM   = 0.010;
    double rxM       = 0.030;
    double ledM      = 0.010;
    double kcmvpM    = 0.030;

    double vtolMotorM = 0.250;
    double vtolEscM   = 0.050;
    double vtolPropM  = 0.040;

    // 주익 전체 질량 (예: 이전 세그먼트 합계 0.866 kg)
    double wingMass   = 0.866;

    // Conventional tail 질량
    double hTailM       = 0.150;
    double elevM        = 0.040;
    double servoElevM   = 0.030;
    double finM         = 0.200;
    double rudderM      = 0.050;
    double servoRudM    = 0.030;

    // V-tail 질량 (예시)
    double vTailM       = 0.180;
    double servoVTailM  = 0.030;

    // Payload
    double payload1M    = 1.000;

    // ===== 동체 / Avionics =====
    addComp("Fuselage", fuselageM, {0.0, 0.0, 0.0});
    addComp("FC",       fcM,       {0.0, 0.0, 0.0});
    addComp("Battery",  batM,      {+0.25, 0.0, +0.05});
    addComp("GPS",      gpsM,      {-0.10, 0.0, -0.10});
    addComp("GPS_Ant",  gpsAntM,   {-0.10, 0.0, -0.20});
    addComp("Receiver", rxM,       {-0.25, 0.0, 0.00});

    addComp("RecAnt_L",  0.0, {-0.25, -0.25, 0.05});
    addComp("RecAnt_R",  0.0, {-0.25,  0.25, 0.05});
    addComp("Telemetry", 0.0, {-0.20,  0.10, 0.00});
    addComp("SBC",       0.0, {+0.05,  0.00, 0.02});
    addComp("PMU",       0.0, {+0.05, -0.05, 0.03});
    addComp("PDB",       0.0, { 0.00, -0.05, 0.04});
    addComp("BEC",       0.0, {+0.05,  0.05, 0.04});
    addComp("HUB",       0.0, { 0.00,  0.05, 0.05});
    addComp("Camera",    0.0, {p.noseX - 0.25, 0.0, 0.00});
    addComp("LiDAR",     0.0, {p.noseX - 0.20, 0.0, 0.05});
    addComp("Airspeed",  0.0, {p.noseX - 0.15, 0.0,-0.05});
    addComp("LED_R",     ledM, {p.wingX, +semiSpan, 0.00});
    addComp("LED_L",     ledM, {p.wingX, -semiSpan, 0.00});
    addComp("KCMVP",     kcmvpM, {-0.10, 0.05, 0.03});

    // Forward motor
    addComp("Motor_FW", 0.0, {p.noseX - 0.05, 0.0, 0.00});
    addComp("ESC_FW",   0.0, {p.noseX - 0.10, 0.10, 0.02});
    addComp("Prop_FW",  0.0, {p.noseX, 0.0, 0.00});

    // ===== VTOL 모터 (쿼드) =====
    if (p.vtolEnabled && p.vtolMotorCount == 4) {
        double y  = p.vtolYSpan * 0.5;
        double xF = p.vtolXFront;
        double xR = p.vtolXRear;
        double z  = p.vtolZ;

        // Front-Right
        addComp("Motor_VTOL_F_R", vtolMotorM, {xF, +y, z});
        addComp("ESC_VTOL_F_R",   vtolEscM,   {xF-0.05, +y, z+0.02});
        addComp("Prop_VTOL_F_R",  vtolPropM,  {xF, +y, z-0.02});

        // Front-Left
        addComp("Motor_VTOL_F_L", vtolMotorM, {xF, -y, z});
        addComp("ESC_VTOL_F_L",   vtolEscM,   {xF-0.05, -y, z+0.02});
        addComp("Prop_VTOL_F_L",  vtolPropM,  {xF, -y, z-0.02});

        // Rear-Right
        addComp("Motor_VTOL_R_R", vtolMotorM, {xR, +y, z});
        addComp("ESC_VTOL_R_R",   vtolEscM,   {xR+0.05, +y, z+0.02});
        addComp("Prop_VTOL_R_R",  vtolPropM,  {xR, +y, z-0.02});

        // Rear-Left
        addComp("Motor_VTOL_R_L", vtolMotorM, {xR, -y, z});
        addComp("ESC_VTOL_R_L",   vtolEscM,   {xR+0.05, -y, z+0.02});
        addComp("Prop_VTOL_R_L",  vtolPropM,  {xR, -y, z-0.02});
    }

    // ===== 주익: 1개 질점 =====
    // 질량은 전체 주익 질량, 위치는 루트 LE에서 chord 방향 40% 지점 (대략적인 구조 중립축 위치 가정)
    double xWing = p.wingX + 0.4 * p.wingChordRoot;
    double zWing = p.wingZRoot;  // 필요하면 상반각 평균 반영해서 살짝 내릴 수 있음

    addComp("Wing", wingMass, {xWing, 0.0, zWing});

    // ===== 꼬리 =====
    double tailX     = -p.tailArm;
    double hSemiSpan = 0.5 * p.hTailSpan;

    if (tailType == FixedWingTailType::CONVENTIONAL) {
        double hY_R = +0.25;
        double hY_L = -0.25;

        addComp("HTail_R", hTailM, {tailX, hY_R, p.hTailZ});
        addComp("HTail_L", hTailM, {tailX, hY_L, p.hTailZ});

        double elevX = tailX - 0.5 * p.hTailChord;
        addComp("Elev_R", elevM, {elevX, hY_R, p.hTailZ});
        addComp("Elev_L", elevM, {elevX, hY_L, p.hTailZ});
        addComp("Servo_Elev", servoElevM, {tailX + 0.1, 0.0, p.hTailZ + 0.02});

        double finRootZ = p.hTailZ - p.finHeight * 0.5;
        addComp("Fin",    finM,   {tailX, 0.0, finRootZ});
        addComp("Rudder", rudderM,{tailX - 0.5*p.finChord, 0.0, finRootZ});
        addComp("Servo_Rudder", servoRudM,
                {tailX + 0.05, 0.0, finRootZ + 0.1});
    }
    else { // V-tail
        double rad     = p.vTailAngleDeg * PI / 180.0;
        double yOffset = 0.5 * p.vTailSpan;
        double zOffset = -std::sin(rad) * yOffset;

        addComp("VTail_R", vTailM, {tailX, +yOffset, p.vTailZ + zOffset});
        addComp("VTail_L", vTailM, {tailX, -yOffset, p.vTailZ + zOffset});

        addComp("Servo_VTail_R", servoVTailM,
                {tailX + 0.1, +0.7*yOffset, p.vTailZ + zOffset + 0.05});
        addComp("Servo_VTail_L", servoVTailM,
                {tailX + 0.1, -0.7*yOffset, p.vTailZ + zOffset + 0.05});
    }

    // ===== Payload =====
    addComp("Payload1", payload1M, {0.30, 0.10, 0.00});
}

// ----------------------------
// main : 메뉴로 Conventional / V-tail / 둘 다 선택
// ----------------------------
int main()
{
    std::cout << std::fixed << std::setprecision(6);

    FixedWingParams params = FixedWingParams::makeDefault();
    // 여기서 sweep 등 수정해서 사용:
    // params.wingSweepLEDeg = 15.0;

    auto runCase = [&](FixedWingTailType tailType, const std::string& tailName)
    {
        std::vector<Component> comps;
        buildVTOLFixedWingHardCoded(params, tailType, comps);

        double totalMass;
        Vec3 cg;
        Inertia I;
        computeCGAndInertia(comps, totalMass, cg, I);

        // MAC & 정적 마진
        double MAC = 0.0, xLE_MAC = 0.0, xAC = 0.0;
        bool macOK = computeWingMACAndAC(params, MAC, xLE_MAC, xAC);

        std::cout << "\n============================================\n";
        std::cout << "Tail Type : " << tailName << "\n";
        std::cout << "Total Mass: " << totalMass << " [kg]\n\n";

        std::cout << "CG (origin = FC, +x forward, +y right, +z down)\n";
        std::cout << "  x_cg = " << cg.x << " [m]\n";
        std::cout << "  y_cg = " << cg.y << " [m]\n";
        std::cout << "  z_cg = " << cg.z << " [m]\n\n";

        if (macOK) {
            double staticMargin = (xAC - cg.x) / MAC;
            double staticMarginPct = staticMargin * 100.0;

            std::cout << "Wing MAC / Aerodynamic Center (with LE sweep)\n";
            std::cout << "  MAC length      = " << MAC      << " [m]\n";
            std::cout << "  x_LE(MAC)       = " << xLE_MAC << " [m] (from FC)\n";
            std::cout << "  x_AC (0.25c)    = " << xAC     << " [m] (from FC)\n";
            std::cout << "  Static Margin   = " << staticMarginPct
                      << " [%MAC]  ( +면 CG가 AC보다 앞쪽 )\n\n";
        } else {
            std::cout << "MAC 계산 불가 (루트 시위가 0)\n\n";
        }

        std::cout << "Inertia about CG (point-mass)\n";
        std::cout << "  Ixx = " << I.Ixx << "  [kg·m^2]\n";
        std::cout << "  Iyy = " << I.Iyy << "  [kg·m^2]\n";
        std::cout << "  Izz = " << I.Izz << "  [kg·m^2]\n";
        std::cout << "  Ixy = " << I.Ixy << "  [kg·m^2]\n";
        std::cout << "  Ixz = " << I.Ixz << "  [kg·m^2]\n";
        std::cout << "  Iyz = " << I.Iyz << "  [kg·m^2]\n\n";

        std::cout << "Components (mass <= 0 인 항목은 CG/관성에 영향 없음):\n";
        for (const auto& c : comps) {
            std::cout << " - " << std::setw(18) << c.name
                      << " : m=" << c.mass << " kg, pos=("
                      << c.pos.x << ", "
                      << c.pos.y << ", "
                      << c.pos.z << ")\n";
        }
        std::cout << std::endl;
    };

    while (true) {
        std::cout << "\n===== Tail Type 선택 메뉴 =====\n";
        std::cout << "  1 : CONVENTIONAL tail만 계산\n";
        std::cout << "  2 : V-TAIL만 계산\n";
        std::cout << "  3 : 둘 다 계산\n";
        std::cout << "  0 : 종료\n";
        std::cout << "선택 입력 >> ";

        int sel = -1;
        if (!(std::cin >> sel)) {
            std::cin.clear();
            std::cin.ignore(std::numeric_limits<std::streamsize>::max(), '\n');
            std::cout << "잘못된 입력입니다. 다시 입력하세요.\n";
            continue;
        }

        if (sel == 0) {
            std::cout << "프로그램을 종료합니다.\n";
            break;
        }
        else if (sel == 1) {
            runCase(FixedWingTailType::CONVENTIONAL, "CONVENTIONAL");
        }
        else if (sel == 2) {
            runCase(FixedWingTailType::V_TAIL, "V_TAIL");
        }
        else if (sel == 3) {
            runCase(FixedWingTailType::CONVENTIONAL, "CONVENTIONAL");
            runCase(FixedWingTailType::V_TAIL, "V_TAIL");
        }
        else {
            std::cout << "지원하지 않는 번호입니다. 0~3 중에서 선택하세요.\n";
        }
    }

    return 0;
}
