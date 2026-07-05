#include <iostream>
#include <vector>
#include <string>
#include <iomanip>

struct Vec3 {
    double x;
    double y;
    double z;
};

struct Component {
    std::string name; // 부품 이름
    double mass;      // 질량 [kg]
    Vec3 pos;         // 위치 [m] (기체 기준점 기준)
};

struct Inertia {
    // CG 기준 관성 모멘트 (Body-fixed axes)
    double Ixx;
    double Iyy;
    double Izz;
    double Ixy;
    double Ixz;
    double Iyz;
};

// ---------------------------------------------------------
// CG + 관성모멘트 계산
//  - 입력: 부품 리스트 comps  (좌표는 "기준점" 기준)
//  - 출력:
//      totalMassOut: 총 질량
//      cgOut       : 기준점 기준 CG 좌표
//      Iout        : CG 기준 관성 텐서
// ---------------------------------------------------------
void computeCGAndInertia(const std::vector<Component>& comps,
                         double& totalMassOut,
                         Vec3& cgOut,
                         Inertia& Iout)
{
    // 1) CG 계산
    double totalMass = 0.0;
    double sumMx = 0.0, sumMy = 0.0, sumMz = 0.0;

    for (const auto& c : comps) {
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

    // 2) CG 기준 관성 모멘트 (부품 자체의 관성 모멘트를 무시하고 한 개의 질점으로 파악)
    Inertia I{0,0,0,0,0,0};

    for (const auto& c : comps) {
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

// ---------------------------------------------------------
// 멀티콥터 한 대의 구성 (예시)
//  - 여기 질량/좌표를 실제 기체 값으로 바꿔서 사용
// ---------------------------------------------------------
void buildMulticopter(std::vector<Component>& comps)
{
    comps.clear();

    // ---------- 질량 설정 ----------
    double fcMASS        = 0.080; // FC[kg]
    double gpsMASS       = 0.040; // GPS
    double pmuMASS       = 0.010; // PMU
    double recMASS       = 0.010; // Receiver
    double recantMASS    = 0.010; // Receiver Antenna
    double telemetryMASS = 0.010; // Telemetry or Datalink
    double gpsantMASS    = 0.010; // GPS Antenna
    double batMASS       = 0.020; // Battery
    double sbcMASS       = 0.010; // S.B.C
    double becMASS       = 0.010; // BEC
    double camMASS       = 0.030; // Camera
    double lidarMASS     = 0.010; // LiDAR
    double servoMASS     = 0.030; // Servo
    double ledMASS       = 0.020; // LED
    double aspMASS       = 0.030; // Airspeed Sensor
    double hubMASS       = 0.030; // HUB
    double kcmvpMASS     = 0.020; // KCMVP
    double pdmMASS       = 0.010; // PDB
    double escMASS       = 0.040; // ESC
    double propMASS      = 0.030; // Prop
    double frameMASS     = 0.500; // Frame

    // ---------- 실제 모터 질량 ----------
    double motorMASS1     = 0.150; // Motor1
    double motorMASS2     = 0.150; // Motor2
    double motorMASS3     = 0.150; // Motor3
    double motorMASS4     = 0.150; // Motor4
    

    // ---------- 좌표계 ----------
    // 원점(0,0,0): 설계 기준점 (보통 FC 근처 / 프레임 중심)
    // x+: 기체 앞쪽, y+: 기체 오른쪽, z+: 기체 아래쪽

    // ---------- 모터 위치 (예: 쿼드 X 타입 예시) ----------
    // 반드시 실제 암 길이·좌표로 수정해서 사용
    comps.push_back({"Motor1", motorMASS1, {+0.18, +0.18,  0.05}}); // Front-Right
    comps.push_back({"Motor2", motorMASS2, {-0.18, +0.18,  0.05}}); // Back-Right
    comps.push_back({"Motor3", motorMASS3, {-0.18, -0.18,  0.05}}); // Back-Left
    comps.push_back({"Motor4", motorMASS4, {+0.18, -0.18,  0.05}}); // Front-Left

    // 모터별 ESC/Prop (원하면 이렇게 분리해서 모델링 가능)
    comps.push_back({"ESC1", escMASS,  {+0.16, +0.16,  0.02}});
    comps.push_back({"Prop1", propMASS,{+0.18, +0.18,  0.07}});

    comps.push_back({"ESC2", escMASS,  {-0.16, +0.16,  0.02}});
    comps.push_back({"Prop2", propMASS,{-0.18, +0.18,  0.07}});

    comps.push_back({"ESC3", escMASS,  {-0.16, -0.16,  0.02}});
    comps.push_back({"Prop3", propMASS,{-0.18, -0.18,  0.07}});

    comps.push_back({"ESC4", escMASS,  {+0.16, -0.16,  0.02}});
    comps.push_back({"Prop4", propMASS,{+0.18, -0.18,  0.07}});

    // ---------- Frame / FC / 전자장비 ----------
    // Frame (기본 구조물)
    comps.push_back({"Frame", frameMASS, {0.0, 0.0, 0.0}});

    // FC (조금 위/아래에 있을 수 있음)
    comps.push_back({"FC", fcMASS, {0.0, 0.0, -0.01}});

    // Battery
    comps.push_back({"Battery", batMASS, {+0.05, 0.0, -0.02}});

    // Camera
    comps.push_back({"Camera", camMASS, {+0.12, 0.0, -0.03}});

    // GPS Module
    comps.push_back({"GPS", gpsMASS, {-0.10, 0.0, -0.10}});

    // GPS Antenna (마스트 위 같은 위치)
    comps.push_back({"GPS_Ant", gpsantMASS, {-0.10, 0.0, -0.20}});

    // LiDAR (기체 전방 하단 예시)
    comps.push_back({"LiDAR", lidarMASS, {+0.10, 0.0, -0.05}});

    // SBC (예: 라즈베리파이 등)
    comps.push_back({"SBC", sbcMASS, {0.0, +0.03, -0.01}});

    // PMU
    comps.push_back({"PMU", pmuMASS, {0.0, -0.03, -0.02}});

    // RC Receiver
    comps.push_back({"Receiver", recMASS, {-0.08, -0.05, -0.02}});

    // RC Receiver Antenna
    comps.push_back({"Rec_Ant", recantMASS, {-0.12, -0.05, 0.00}});

    // Telemetry / Datalink
    comps.push_back({"Telemetry", telemetryMASS, {-0.05, +0.10, -0.01}});

    // BEC
    comps.push_back({"BEC", becMASS, {+0.03, +0.02, -0.02}});

    // PDB
    comps.push_back({"PDB", pdmMASS, {0.0, -0.02, -0.03}});

    // Airspeed Sensor
    comps.push_back({"Airspeed", aspMASS, {+0.20, 0.0, -0.02}});

    // LED
    comps.push_back({"LED", ledMASS, {+0.05, -0.10, -0.03}});

    // Servo (있다면)
    comps.push_back({"Servo", servoMASS, {0.00, -0.15, -0.05}});

    // HUB (전원/신호 허브)
    comps.push_back({"HUB", hubMASS, {0.02, 0.02, -0.04}});

    // KCMVP Module
    comps.push_back({"KCMVP", kcmvpMASS, {0.0, -0.04, -0.01}});
}

int main()
{
    std::cout << std::fixed << std::setprecision(6);

    std::vector<Component> components;
    buildMulticopter(components);

    double totalMass;
    Vec3 cg;
    Inertia I;

    computeCGAndInertia(components, totalMass, cg, I);

    std::cout << "========== MULTICOPTER MASS PROPERTIES ==========\n\n";
    std::cout << "Total Mass: " << totalMass << " [kg]\n\n";

    std::cout << "Center of Gravity (body axes, origin = design reference):\n";
    std::cout << "  x_cg = " << cg.x << " [m]  ( +x = forward )\n";
    std::cout << "  y_cg = " << cg.y << " [m]  ( +y = right   )\n";
    std::cout << "  z_cg = " << cg.z << " [m]  ( +z = down    )\n\n";

    std::cout << "Inertia tensor about CG (body axes):\n";
    std::cout << "  Ixx = " << I.Ixx << "  [kg·m^2]\n";
    std::cout << "  Iyy = " << I.Iyy << "  [kg·m^2]\n";
    std::cout << "  Izz = " << I.Izz << "  [kg·m^2]\n";
    std::cout << "  Ixy = " << I.Ixy << "  [kg·m^2]\n";
    std::cout << "  Ixz = " << I.Ixz << "  [kg·m^2]\n";
    std::cout << "  Iyz = " << I.Iyz << "  [kg·m^2]\n\n";

    std::cout << "Inertia matrix (about CG):\n";
    std::cout << "  [ " << I.Ixx << "   " << I.Ixy << "   " << I.Ixz << " ]\n";
    std::cout << "  [ " << I.Ixy << "   " << I.Iyy << "   " << I.Iyz << " ]\n";
    std::cout << "  [ " << I.Ixz << "   " << I.Iyz << "   " << I.Izz << " ]\n\n";

    std::cout << "Components (" << components.size() << "):\n";
    for (const auto& c : components) {
        std::cout << " - " << std::setw(12) << c.name
                  << " : m=" << c.mass << " kg, pos=("
                  << c.pos.x << ", "
                  << c.pos.y << ", "
                  << c.pos.z << ")\n";
    }

    return 0;
}
