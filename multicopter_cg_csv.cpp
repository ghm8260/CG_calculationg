#include <iostream>
#include <vector>
#include <string>
#include <iomanip>
#include <fstream>
#include <sstream>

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
    double Ixx;
    double Iyy;
    double Izz;
    double Ixy;
    double Ixz;
    double Iyz;
};

// 문자열 앞뒤 공백 제거용 유틸
static void trim(std::string& s) {
    size_t start = s.find_first_not_of(" \t\r\n");
    size_t end   = s.find_last_not_of(" \t\r\n");
    if (start == std::string::npos) {
        s.clear();
    } else {
        s = s.substr(start, end - start + 1);
    }
}

// ---------------------------------------------------------
// CG + 관성모멘트 계산 (질점 모델)
// ---------------------------------------------------------
void computeCGAndInertia(const std::vector<Component>& comps,
                         double& totalMassOut,
                         Vec3& cgOut,
                         Inertia& Iout)
{
    // 1) CG 계산
    double totalMass = 7.0;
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

    // 2) CG 기준 관성 모멘트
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
// CSV 파일에서 부품 리스트 읽기
// 포맷: Name,Mass_kg,x_m,y_m,z_m
//
// - #으로 시작하는 줄 → 무시
// - 완전 빈 줄 → 무시
// - Name/Mass/x/y/z 중 하나라도 비어 있으면 → 그 줄 전체 무시
//   (병합된 "Avionic" 같은 행도 여기서 자동 무시됨)
// ---------------------------------------------------------
bool loadComponentsFromCSV(const std::string& filename,
                           std::vector<Component>& comps)
{
    comps.clear();

    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cerr << "ERROR: cannot open file: " << filename << "\n";
        return false;
    }

    std::string line;
    int lineNumber = 0;

    while (std::getline(fin, line)) {
        ++lineNumber;
        trim(line);
        if (line.empty()) continue;          // 완전 빈 줄
        if (line[0] == '#') continue;        // 주석 줄

        std::stringstream ss(line);
        std::string name, massStr, xStr, yStr, zStr;

        if (!std::getline(ss, name, ',')) continue;
        if (!std::getline(ss, massStr, ',')) continue;
        if (!std::getline(ss, xStr, ',')) continue;
        if (!std::getline(ss, yStr, ',')) continue;
        if (!std::getline(ss, zStr, ',')) continue;

        trim(name);
        trim(massStr);
        trim(xStr);
        trim(yStr);
        trim(zStr);

        // 하나라도 비어 있으면(병합된 행/불완전 행) → 무시
        if (name.empty() || massStr.empty() ||
            xStr.empty()   || yStr.empty()   || zStr.empty()) {
            std::cerr << "SKIP line " << lineNumber
                      << ": incomplete data (" << line << ")\n";
            continue;
        }

        try {
            double mass = std::stod(massStr);
            double x    = std::stod(xStr);
            double y    = std::stod(yStr);
            double z    = std::stod(zStr);

            Component c;
            c.name = name;
            c.mass = mass;
            c.pos  = {x, y, z};

            comps.push_back(c);
        }
        catch (const std::exception& e) {
            std::cerr << "SKIP line " << lineNumber
                      << ": invalid numeric value (" << line << ")\n";
            continue;
        }
    }

    return !comps.empty();
}

int main(int argc, char* argv[])
{
    std::cout << std::fixed << std::setprecision(6);

    // 기본 CSV 파일 이름
    std::string filename = "components.csv";
    if (argc >= 2) {
        filename = argv[1]; // 인자로 다른 파일 이름 넘길 수 있음
    }

    std::vector<Component> components;
    if (!loadComponentsFromCSV(filename, components)) {
        std::cerr << "No components loaded. Check the CSV file.\n";
        return 1;
    }

    double totalMass;
    Vec3 cg;
    Inertia I;

    computeCGAndInertia(components, totalMass, cg, I);

    std::cout << "========== MULTICOPTER MASS PROPERTIES ==========\n\n";
    std::cout << "Source file          : " << filename << "\n";
    std::cout << "Components loaded    : " << components.size() << "\n\n";

    std::cout << "Total Mass           : " << totalMass << " [kg]\n\n";

    std::cout << "Center of Gravity (body axes, origin = design reference)\n";
    std::cout << "  x_cg = " << cg.x << " [m]  ( +x = forward )\n";
    std::cout << "  y_cg = " << cg.y << " [m]  ( +y = right   )\n";
    std::cout << "  z_cg = " << cg.z << " [m]  ( +z = down    )\n\n";

    std::cout << "Inertia tensor about CG (point-mass model)\n";
    std::cout << "  Ixx = " << I.Ixx << "  [kg·m^2]\n";
    std::cout << "  Iyy = " << I.Iyy << "  [kg·m^2]\n";
    std::cout << "  Izz = " << I.Izz << "  [kg·m^2]\n";
    std::cout << "  Ixy = " << I.Ixy << "  [kg·m^2]\n";
    std::cout << "  Ixz = " << I.Ixz << "  [kg·m^2]\n";
    std::cout << "  Iyz = " << I.Iyz << "  [kg·m^2]\n\n";

    std::cout << "Inertia matrix (about CG)\n";
    std::cout << "  [ " << I.Ixx << "   " << I.Ixy << "   " << I.Ixz << " ]\n";
    std::cout << "  [ " << I.Ixy << "   " << I.Iyy << "   " << I.Iyz << " ]\n";
    std::cout << "  [ " << I.Ixz << "   " << I.Iyz << "   " << I.Izz << " ]\n\n";

    std::cout << "Components:\n";
    for (const auto& c : components) {
        std::cout << " - " << std::setw(16) << c.name
                  << " : m=" << c.mass << " kg, pos=("
                  << c.pos.x << ", "
                  << c.pos.y << ", "
                  << c.pos.z << ")\n";
    }

    return 0;
}
