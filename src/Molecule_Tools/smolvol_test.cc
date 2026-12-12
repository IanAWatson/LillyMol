#include "Molecule_Tools/smolvol.h"

#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <thread>
#include <vector>

#include "gtest/gtest.h"

namespace smolvol {
namespace {
constexpr double kPi = 3.14159265358979323846;

testing::AssertionResult
CheckTotals(const std::vector<Sphere>& spheres, double expected_volume,
            double expected_area) {
  std::vector<double> volumes(spheres.size()), areas(spheres.size());
  if (!Calculate(spheres, volumes, areas)) {
    return testing::AssertionFailure() << "Calculation failed";
  }
  const double volume = std::accumulate(volumes.begin(), volumes.end(), 0.0);
  const double area = std::accumulate(areas.begin(), areas.end(), 0.0);
  if (std::abs(volume - expected_volume) > 1e-10 ||
      std::abs(area - expected_area) > 1e-10) {
    return testing::AssertionFailure() << volume << ' ' << area;
  }
  return testing::AssertionSuccess();
}

TEST(Smolvol, AnalyticalSphereCases) {
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}}, 4 * kPi / 3, 4 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 2}}, 32 * kPi / 3, 16 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}, {3, 0, 0, 1}}, 8 * kPi / 3, 8 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}, {2, 0, 0, 1}}, 8 * kPi / 3, 8 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}, {1, 0, 0, 1}}, 9 * kPi / 4, 6 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}, {0, 0, 0, 1}}, 4 * kPi / 3, 4 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 2}, {0, 0, 0, 1}}, 32 * kPi / 3, 16 * kPi));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}, {0, 0, 0, 2}}, 32 * kPi / 3, 16 * kPi));
}

TEST(Smolvol, MaximumNumberOfDisjointSpheres) {
  std::vector<Sphere> spheres(kMaxSpheres);
  for (int i = 0; i < kMaxSpheres; ++i) {
    spheres[i] = {3.0 * i, 0, 0, 1};
  }
  std::vector<double> volumes(kMaxSpheres), areas(kMaxSpheres);
  ASSERT_TRUE(Calculate(spheres, volumes, areas));
  for (int i = 0; i < kMaxSpheres; ++i) {
    EXPECT_NEAR(volumes[i], 4 * kPi / 3, 1e-12);
    EXPECT_NEAR(areas[i], 4 * kPi, 1e-12);
  }
}

TEST(Smolvol, InvalidInputsLeaveOutputsUntouched) {
  std::vector<double> volume(1, -7), area(1, -8);
  EXPECT_FALSE(Calculate({}, volume, area));
  EXPECT_FALSE(Calculate(std::vector<Sphere>(kMaxSpheres + 1), volume, area));
  EXPECT_FALSE(Calculate(std::vector<Sphere>{{0, 0, 0, 1}}, {}, area));
  const double nan = std::numeric_limits<double>::quiet_NaN();
  const double inf = std::numeric_limits<double>::infinity();
  const double tiny = std::numeric_limits<double>::denorm_min();
  const double huge = std::numeric_limits<double>::max();
  for (const Sphere& sphere :
       {Sphere{0, 0, 0, 0}, Sphere{0, 0, 0, -1}, Sphere{nan, 0, 0, 1},
        Sphere{0, inf, 0, 1}, Sphere{0, 0, -inf, 1}, Sphere{0, 0, 0, nan},
        Sphere{0, 0, 0, inf}, Sphere{0, 0, 0, tiny}, Sphere{0, 0, 0, huge}}) {
    EXPECT_FALSE(Calculate(std::array<Sphere, 1>{sphere}, volume, area));
    EXPECT_EQ(volume[0], -7);
    EXPECT_EQ(area[0], -8);
  }
}

TEST(Smolvol, PlaneLimitFailsWithoutOverwritingOutput) {
  std::vector<Sphere> spheres(500);
  // Distinct centres, all spheres intersect, none contains another.
  for (int i = 0; i < 500; ++i) {
    spheres[i] = {0.001 * (i % 10), 0.001 * ((i / 10) % 10), 0.001 * (i / 100), 1};
  }
  std::vector<double> volumes(500, -7), areas(500, -8);
  EXPECT_FALSE(Calculate(spheres, volumes, areas));
  EXPECT_TRUE(
      std::all_of(volumes.begin(), volumes.end(), [](double v) { return v == -7; }));
  EXPECT_TRUE(std::all_of(areas.begin(), areas.end(), [](double a) { return a == -8; }));
  EXPECT_TRUE(CheckTotals({{0, 0, 0, 1}}, 4 * kPi / 3, 4 * kPi));
}

TEST(Smolvol, ConcurrentCallsUseIndependentResults) {
  std::array<int, 4> failures{};
  std::vector<std::thread> threads;
  for (int i = 0; i < 4; ++i) {
    threads.emplace_back([i, &failures]() {
      for (int j = 0; j < 20; ++j) {
        if (!CheckTotals({{0, 0, 0, 1}, {1, 0, 0, 1}}, 9 * kPi / 4, 6 * kPi)) {
          ++failures[i];
        }
      }
    });
  }
  for (auto& thread : threads) {
    thread.join();
  }
  EXPECT_EQ(std::accumulate(failures.begin(), failures.end(), 0), 0);
}
}  // namespace
}  // namespace smolvol

namespace smolvol {
namespace {
TEST(Smolvol, OriginalImplementationReferenceAndGeometricInvariance) {
  std::vector<Sphere> spheres = {
      {-1.047735535147968, 0.027530408712653998, -1.3359429591118204, 0.651132563246281},
      {-1.2441752938679214, 1.414571308489681, -0.7485512683751794, 0.7143394313961293},
      {1.4397827014305729, -0.7283800009047603, -1.7007982808430295, 0.4501796578412142},
      {1.4497232089566143, -1.946534689768804, 1.070190246696416, 0.4109321033375446},
      {-0.8153305632031485, -0.015208362716725876, -1.8319536441842765,
       0.4851279241356734},
      {-0.7705838907777274, -1.3204055110572464, -0.03796566583307026, 0.453793189014619},
      {1.4833639321772267, 1.607777770058111, 1.3218029150411286, 0.5197589185101201},
      {-0.1216787499994334, 0.6038945686490149, -1.1866496730537675, 0.8574268463101344},
      {-1.879163209364581, 0.025692202456167657, -1.3350970147432006, 0.8866481309169021},
      {-1.240691004340965, -0.7357673851060116, -0.9788096970148037, 0.25088424654946373},
      {-0.360717259625686, -0.3186344518466031, 1.7560230402542554, 0.39665471556584414},
      {0.10594618062111705, -0.35020259520237174, -0.46017959802207065,
       0.41889467172334716},
      {-0.7798337715594323, -1.6898571797612276, 1.0432548980820786, 0.3854235846112828},
      {-0.8737309939381324, 0.9490200154896296, 1.9235751822434142, 0.2938608338799795},
      {-0.9221277073718723, -0.26199865194219596, 0.5176349774170177, 0.3673985018968786},
      {1.7471563347951045, 1.6115371917817893, 0.9999533441144668, 0.8955314072186782},
      {1.903400964417628, -0.02221605689115913, 0.5887550370249697, 0.5392285983548024},
      {1.3403128164650386, -0.9158832979372034, 1.0239646580463022, 0.6210151793965576},
      {-0.53948949089171, -1.7189299119784107, 0.7990827280644677, 0.5724638331595515},
      {1.1624108141714262, 1.440804633826009, -1.5761690246502216, 0.3101073190592216},
      {-0.796740425785206, 1.996062760505525, 0.45630922424202414, 0.9680790970478264},
      {-0.5542282691030311, 0.1521279337108874, 1.101708841640444, 0.8093843118670956},
      {-1.6515626778004475, -1.9350053620568044, -1.1406897733949273, 0.2789770370492846},
      {1.4475460538940101, 0.8110273215348616, 0.8599697656356291, 0.35423583224895916},
      {1.626291950487924, 0.3152486109178856, 1.324150127099403, 0.6531856435160358},
      {-1.1804363814798942, 1.2997096565636115, -1.990140081270344, 0.30694258872570956},
      {1.3397734094784677, 1.6230191051360854, -1.9126118355040371, 0.9803059940344565},
      {1.250024745268584, 0.7281720027661347, 0.9843989169010632, 0.9209909117718615},
      {-1.055129255441718, -1.1244444913944904, -0.30827107567548895, 0.5066720092338324},
      {1.5339707144454868, -0.4587114164153614, 0.1364451966901381, 0.6824318752162191},
      {0.5564836429872759, 1.6428930375671444, 1.5203808952478628, 0.4671308055450676},
      {1.462777880879833, -0.31806417348531735, 1.793727732829781, 0.3468592012478145},
      {0.8892347402789187, 1.05636658705729, 0.06315247904200083, 0.22048954533580006},
      {1.113193846906802, -1.6703630088087587, -0.6257019571452935, 0.7759819143647098},
      {-0.5791729851309828, 0.37209123285449364, 1.092371184070263, 0.8102722604004633},
      {-1.2157757036054084, -0.6789700891497636, -1.2287117808122727,
       0.21855070528526693},
      {1.6019847417733817, 0.5759237037553349, 1.1088147253128176, 0.7809940882796624},
      {1.0826693659676865, 1.2630078272574563, 0.23116752278515262, 0.9301376856985877},
      {-0.3566727281690265, -1.873424785307753, 1.4204607912242224, 0.4569082481616169},
      {-1.468614367100348, 0.585085127170164, -0.11171465450760643, 0.4887401871609385},
  };
  const std::vector<double> expected_volumes = {0.6548560110413535,
                                                1.4580704698819094,
                                                0.38216086347808104,
                                                0.29066907094570993,
                                                0.3015640267740727,
                                                0.2935660647948289,
                                                0.011899260141259459,
                                                2.557852628600657,
                                                2.7566755931138958,
                                                0.05731523158330207,
                                                0.1856172296731198,
                                                0.30606509202985777,
                                                0.07501333556381216,
                                                0.10505264053306576,
                                                0.13702161225223408,
                                                2.3554853539987097,
                                                0.395748217937747,
                                                0.9618251901153171,
                                                0.716971771946535,
                                                0.0,
                                                3.7637442425646843,
                                                1.2913813948034638,
                                                0.09094817349011103,
                                                0.0,
                                                0.3955399802841743,
                                                0.12113232806602331,
                                                3.94614994678858,
                                                2.040414436305931,
                                                0.473689989076984,
                                                1.213822572516853,
                                                0.4152792484702339,
                                                0.15763904848520255,
                                                0.0,
                                                1.9572369561282141,
                                                1.3470743465694024,
                                                0.025091921280266074,
                                                0.5272588358720963,
                                                2.6512111830342975,
                                                0.3425591991046062,
                                                0.4795359312555141};
  const std::vector<double> expected_areas = {1.6695237369871836,
                                              5.161884830297614,
                                              2.5467223373265484,
                                              2.1220226060577514,
                                              1.587628877404098,
                                              1.6407224441368993,
                                              0.25983933088080813,
                                              7.8246817452540105,
                                              8.322685730953125,
                                              0.5504751513362665,
                                              1.2733097164102891,
                                              2.105387395781904,
                                              0.6265305945442131,
                                              1.0159318458366233,
                                              1.03146305693139,
                                              6.080298132110474,
                                              1.5003676197847495,
                                              4.241268523203018,
                                              3.041568068103221,
                                              0.0,
                                              11.04171092053303,
                                              3.755283339745059,
                                              0.9780178446089518,
                                              0.0,
                                              1.653161602385696,
                                              1.183924934323171,
                                              12.076280174157166,
                                              3.72024316541952,
                                              2.495544343992476,
                                              4.283306000290878,
                                              2.3923581523916893,
                                              1.2187598014315404,
                                              0.0,
                                              7.5668140709075224,
                                              4.582843261187508,
                                              0.22881417662748132,
                                              1.1536036929754645,
                                              7.018596330830838,
                                              1.9647959977964364,
                                              2.753459852974249};
  std::vector<double> volumes(spheres.size()), areas(spheres.size());
  ASSERT_TRUE(Calculate(spheres, volumes, areas));
  for (size_t i = 0; i < spheres.size(); ++i) {
    EXPECT_NEAR(volumes[i], expected_volumes[i], 1e-11);
    EXPECT_NEAR(areas[i], expected_areas[i], 1e-11);
  }
  // Translate, rotate by a quarter turn, scale and reverse atom ordering.
  for (Sphere& sphere : spheres) {
    const double x = sphere._x;
    sphere._x = 2 * sphere._y + 5;
    sphere._y = -2 * x - 3;
    sphere._z = 2 * sphere._z + 1;
    sphere._radius *= 2;
  }
  std::reverse(spheres.begin(), spheres.end());
  ASSERT_TRUE(Calculate(spheres, volumes, areas));
  for (size_t i = 0; i < spheres.size(); ++i) {
    const size_t j = spheres.size() - 1 - i;
    EXPECT_NEAR(volumes[i], 8 * expected_volumes[j], 1e-10);
    EXPECT_NEAR(areas[i], 4 * expected_areas[j], 1e-10);
  }
}
}  // namespace
}  // namespace smolvol
