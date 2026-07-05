#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <cmath>
#include <fstream>
#include <sstream>
#include <unordered_map>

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
    double wingX;            // 주익 루트 근처 x 위치 [m]
    double wingZRoot;        // 루트 z 위치 [m]
    double wingDihedralDeg;  // 상반각 [deg]
    double wingTwistRootDeg; // 참고용
    double wingTwistTipDeg;  // 참고용
    int    wingSegments;     // 한쪽 날개 분할 개수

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
        p.wingX           = 0.10;
        p.wingZRoot       = 0.00;
        p.wingDihedralDeg = 5.0;
        p.wingTwistRootDeg = 0.0;
        p.wingTwistTipDeg  = -3.0;
        p.wingSegments    = 8;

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
// 문자열 trim
// ----------------------------
static void trim(std::string& s)
{
    size_t start = s.find_first_not_of(" \t\r\n");
    size_t end   = s.find_last_not_of(" \t\r\n");
    if (start == std::string::npos) {
        s.clear();
    } else {
        s = s.substr(start, end - start + 1);
    }
}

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
        if (c.mass <= 0.0) continue; // 질량 0인 항목은 무시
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
// 기하 기반 기본 컴포넌트 생성
//  - 모든 mass = 0
//  - pos만 설정 (나중에 CSV로 mass/pos override)
// ----------------------------
void buildBaseVTOLFixedWing(const FixedWingParams& p,
                            FixedWingTailType tailType,
                            std::vector<Component>& comps)
{
    comps.clear();
    comps.reserve(128);

    const double semiSpan    = 0.5 * p.wingSpan;
    const double dihedralRad = p.wingDihedralDeg * PI / 180.0;

    auto addComp = [&](const std::string& name, const Vec3& pos) {
        comps.push_back({name, 0.0, pos}); // mass=0
    };

    // 동체/Avionics 기본 위치 (mass=0)
    addComp("Fuselage", {0.0, 0.0, 0.0});
    addComp("FC",       {0.0, 0.0, 0.0});
    addComp("Battery",  {+0.25, 0.0, +0.05});
    addComp("GPS",      {-0.10, 0.0, -0.10});
    addComp("GPS_Ant",  {-0.10, 0.0, -0.20});
    addComp("Receiver", {-0.25, 0.0, 0.00});
    addComp("RecAnt_L", {-0.25,-0.25,0.05});
    addComp("RecAnt_R", {-0.25,+0.25,0.05});
    addComp("Telemetry",{-0.20,+0.10,0.00});
    addComp("SBC",      {+0.05, 0.0, 0.02});
    addComp("PMU",      {+0.05,-0.05,0.03});
    addComp("PDB",      { 0.00,-0.05,0.04});
    addComp("BEC",      {+0.05,+0.05,0.04});
    addComp("HUB",      { 0.00,+0.05,0.05});
    addComp("Camera",   {p.noseX - 0.25, 0.0, 0.00});
    addComp("LiDAR",    {p.noseX - 0.20, 0.0, +0.05});
    addComp("Airspeed", {p.noseX - 0.15, 0.0, -0.05});
    addComp("LED_R",    {p.wingX, +semiSpan, 0.00});
    addComp("LED_L",    {p.wingX, -semiSpan, 0.00});
    addComp("KCMVP",    {-0.10,+0.05,0.03});

    // 전진 추진 모터/ESC/Prop
    addComp("Motor_FW", {p.noseX - 0.05, 0.0, 0.00});
    addComp("ESC_FW",   {p.noseX - 0.10, 0.10, 0.02});
    addComp("Prop_FW",  {p.noseX, 0.0, 0.00});

    // VTOL 모터 (쿼드)
    if (p.vtolEnabled && p.vtolMotorCount == 4) {
        double y  = p.vtolYSpan * 0.5;
        double xF = p.vtolXFront;
        double xR = p.vtolXRear;
        double z  = p.vtolZ;

        addComp("Motor_VTOL_F_R", {xF, +y, z});
        addComp("ESC_VTOL_F_R",   {xF-0.05, +y, z+0.02});
        addComp("Prop_VTOL_F_R",  {xF, +y, z-0.02});

        addComp("Motor_VTOL_F_L", {xF, -y, z});
        addComp("ESC_VTOL_F_L",   {xF-0.05, -y, z+0.02});
        addComp("Prop_VTOL_F_L",  {xF, -y, z-0.02});

        addComp("Motor_VTOL_R_R", {xR, +y, z});
        addComp("ESC_VTOL_R_R",   {xR+0.05, +y, z+0.02});
        addComp("Prop_VTOL_R_R",  {xR, +y, z-0.02});

        addComp("Motor_VTOL_R_L", {xR, -y, z});
        addComp("ESC_VTOL_R_L",   {xR+0.05, -y, z+0.02});
        addComp("Prop_VTOL_R_L",  {xR, -y, z-0.02});
    }

    // 주익 (테이퍼 + 상반각 + 분할) — mass=0, 위치만
    double Cr = p.wingChordRoot;
    // double Ct = p.wingChordTip; // 필요시 사용

    int N = (p.wingSegments > 1) ? p.wingSegments : 1;
    double dy = semiSpan / N;

    for (int i = 0; i < N; ++i) {
        double yCenter  = (i + 0.5) * dy;
        double zLocal   = p.wingZRoot - yCenter * std::tan(dihedralRad);

        addComp("Wing_R_seg" + std::to_string(i),
                {p.wingX, +yCenter, zLocal});
    }
    for (int i = 0; i < N; ++i) {
        double yCenter  = (i + 0.5) * dy;
        double zLocal   = p.wingZRoot - yCenter * std::tan(dihedralRad);

        addComp("Wing_L_seg" + std::to_string(i),
                {p.wingX, -yCenter, zLocal});
    }

    // 에일러론 / 플랩 위치
    double ailY_R = (p.aileronInnerRatio + p.aileronOuterRatio) * 0.5 * semiSpan;
    double ailY_L = -ailY_R;
    double ailX   = p.wingX + 0.7 * Cr;
    double ailZ_R = p.wingZRoot - ailY_R * std::tan(dihedralRad);
    double ailZ_L = p.wingZRoot - std::fabs(ailY_L) * std::tan(dihedralRad);

    addComp("Aileron_R", {ailX, ailY_R, ailZ_R});
    addComp("Aileron_L", {ailX, ailY_L, ailZ_L});

    double flapY_R = (p.flapInnerRatio + p.flapOuterRatio) * 0.5 * semiSpan;
    double flapY_L = -flapY_R;
    double flapX   = p.wingX + 0.7 * Cr;
    double flapZ_R = p.wingZRoot - flapY_R * std::tan(dihedralRad);
    double flapZ_L = p.wingZRoot - std::fabs(flapY_L) * std::tan(dihedralRad);

    addComp("Flap_R", {flapX, flapY_R, flapZ_R});
    addComp("Flap_L", {flapX, flapY_L, flapZ_L});

    // 서보 위치
    addComp("Servo_Ail_R",  {p.wingX, ailY_R,  ailZ_R + 0.02});
    addComp("Servo_Ail_L",  {p.wingX, ailY_L,  ailZ_L + 0.02});
    addComp("Servo_Flap_R", {p.wingX, flapY_R, flapZ_R + 0.02});
    addComp("Servo_Flap_L", {p.wingX, flapY_L, flapZ_L + 0.02});

    // 꼬리
    double tailX     = -p.tailArm;
    double hSemiSpan = 0.5 * p.hTailSpan;

    if (tailType == FixedWingTailType::CONVENTIONAL) {
        double hY_R = +0.5 * hSemiSpan;
        double hY_L = -0.5 * hSemiSpan;

        addComp("HTail_R", {tailX, hY_R, p.hTailZ});
        addComp("HTail_L", {tailX, hY_L, p.hTailZ});

        double elevX = tailX - 0.5 * p.hTailChord;
        addComp("Elev_R", {elevX, hY_R, p.hTailZ});
        addComp("Elev_L", {elevX, hY_L, p.hTailZ});
        addComp("Servo_Elev", {tailX + 0.1, 0.0, p.hTailZ + 0.02});

        double finRootZ = p.hTailZ - p.finHeight * 0.5;
        addComp("Fin",    {tailX, 0.0, finRootZ});
        addComp("Rudder", {tailX - 0.5*p.finChord, 0.0, finRootZ});
        addComp("Servo_Rudder", {tailX + 0.05, 0.0, finRootZ + 0.1});
    }
    else { // V-tail
        double rad     = p.vTailAngleDeg * PI / 180.0;
        double yOffset = 0.5 * p.vTailSpan;
        double zOffset = -std::sin(rad) * yOffset;

        addComp("VTail_R", {tailX, +yOffset, p.vTailZ + zOffset});
        addComp("VTail_L", {tailX, -yOffset, p.vTailZ + zOffset});

        addComp("Servo_VTail_R", {tailX + 0.1, +0.7*yOffset, p.vTailZ + zOffset + 0.05});
        addComp("Servo_VTail_L", {tailX + 0.1, -0.7*yOffset, p.vTailZ + zOffset + 0.05});
    }
}

// ----------------------------
// override 구조체
//  - mass: 반드시 있어야 적용 (없으면 무시)
//  - x/y/z: 있으면 override, 없으면 원래 pos 유지
// ----------------------------
struct Override {
    bool  hasMass = false;
    double mass   = 0.0;
    bool  hasX = false, hasY = false, hasZ = false;
    double x = 0.0, y = 0.0, z = 0.0;
};

// ----------------------------
// CSV에서 override 읽기
// 포맷: Name,Mass_kg,X_m,Y_m,Z_m
//  * Name,Mass_kg는 필수
//  * X/Y/Z는 선택 (비어있으면 원래 좌표 유지)
// ----------------------------
bool loadOverridesFromCSV(const std::string& filename,
                          std::unordered_map<std::string, Override>& out)
{
    out.clear();

    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cerr << "WARN: override CSV not found: "
                  << filename << " (all masses remain 0)\n";
        return false;
    }

    std::string line;
    int lineNumber = 0;

    while (std::getline(fin, line)) {
        ++lineNumber;
        trim(line);
        if (line.empty()) continue;
        if (line[0] == '#') continue;

        std::stringstream ss(line);
        std::string name, massStr, xStr, yStr, zStr;

        if (!std::getline(ss, name, ',')) continue;
        std::getline(ss, massStr, ',');
        std::getline(ss, xStr, ',');
        std::getline(ss, yStr, ',');
        std::getline(ss, zStr, ',');

        trim(name);
        trim(massStr);
        trim(xStr);
        trim(yStr);
        trim(zStr);

        // 헤더 행 (Name,Mass_kg,...) 무시
        if (lineNumber == 1 && name == "Name") continue;

        // 이름 또는 질량이 없으면 무시
        if (name.empty() || massStr.empty()) {
            continue;
        }

        Override ov;
        try {
            ov.mass   = std::stod(massStr);
            ov.hasMass = true;
        } catch (...) {
            std::cerr << "SKIP line " << lineNumber
                      << " (invalid mass): " << line << "\n";
            continue;
        }

        if (!xStr.empty()) {
            try { ov.x = std::stod(xStr); ov.hasX = true; } catch (...) {}
        }
        if (!yStr.empty()) {
            try { ov.y = std::stod(yStr); ov.hasY = true; } catch (...) {}
        }
        if (!zStr.empty()) {
            try { ov.z = std::stod(zStr); ov.hasZ = true; } catch (...) {}
        }

        out[name] = ov;
    }

    std::cerr << "INFO: loaded " << out.size()
              << " overrides from " << filename << "\n";
    return !out.empty();
}

// ----------------------------
// override 적용
// 1) 이름이 같은 컴포넌트 있으면
//      - mass는 반드시 override
//      - X/Y/Z는 있으면 override, 없으면 원래 pos 유지
// 2) 이름이 없으면 (새 부품)
//      - mass + X/Y/Z 모두 있어야 추가
// ----------------------------
void applyOverrides(const std::unordered_map<std::string, Override>& ov,
                    std::vector<Component>& comps)
{
    if (ov.empty()) return;

    std::unordered_map<std::string, size_t> nameToIndex;
    for (size_t i = 0; i < comps.size(); ++i) {
        nameToIndex[comps[i].name] = i;
    }

    for (const auto& kv : ov) {
        const std::string& name = kv.first;
        const Override&    o    = kv.second;

        auto it = nameToIndex.find(name);
        if (it != nameToIndex.end()) {
            // 기존 컴포넌트 override
            Component& c = comps[it->second];
            if (o.hasMass) c.mass = o.mass;
            if (o.hasX)    c.pos.x = o.x;
            if (o.hasY)    c.pos.y = o.y;
            if (o.hasZ)    c.pos.z = o.z;
        } else {
            // 새 컴포넌트 추가: 좌표 3개 다 있어야 의미 있음
            if (!(o.hasX && o.hasY && o.hasZ)) {
                std::cerr << "WARN: override for new component '" << name
                          << "' has no full position (X,Y,Z). Skipping.\n";
                continue;
            }
            Component c;
            c.name = name;
            c.mass = o.mass;
            c.pos  = {o.x, o.y, o.z};
            comps.push_back(c);
        }
    }
}

// ----------------------------
// main
// ----------------------------
int main()
{
    std::cout << std::fixed << std::setprecision(6);

    FixedWingParams params = FixedWingParams::makeDefault();

    // 하나의 CSV로 mass + optional pos override
    std::unordered_map<std::string, Override> overrides;
    loadOverridesFromCSV("component_vtol.csv", overrides);

    // 공통 실행 함수 (타입별 한 번 계산해서 출력)
    auto runCase = [&](FixedWingTailType tailType, const std::string& tailName)
    {
        std::vector<Component> comps;
        buildBaseVTOLFixedWing(params, tailType, comps);

        // CSV에 정의된 mass/pos 덮어쓰기 + 새 부품 추가
        applyOverrides(overrides, comps);

        double totalMass;
        Vec3 cg;
        Inertia I;
        computeCGAndInertia(comps, totalMass, cg, I);

        std::cout << "\n============================================\n";
        std::cout << "Tail Type : " << tailName << "\n";
        std::cout << "Total Mass: " << totalMass << " [kg]\n\n";

        std::cout << "CG (origin = FC, +x forward, +y right, +z down)\n";
        std::cout << "  x_cg = " << cg.x << " [m]\n";
        std::cout << "  y_cg = " << cg.y << " [m]\n";
        std::cout << "  z_cg = " << cg.z << " [m]\n\n";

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
            // 잘못된 입력 처리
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
