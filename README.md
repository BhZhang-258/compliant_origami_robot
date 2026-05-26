# Origami Robot Simulation

基于离散微分几何（Discrete Differential Geometry）的柔性折纸机器人仿真框架，以磁力爬行机器人为示例。

## 项目结构

```
compliant_origami_robot/
├── CMakeLists.txt              # 构建配置
├── README.md                   # 本文件
├── .gitignore
├── src/                        # C++ 源码
│   ├── main.cpp                # 程序入口
│   ├── world.h / world.cpp     # 仿真世界（时间步进主循环）
│   ├── physicalbuilder.h/.cpp  # 建造者模式：组装所有物理对象
│   ├── elasticPlate.h/.cpp     # 薄壳网格、状态向量、DOF映射
│   ├── connection.h/.cpp       # 铰链/绑扎连接（Union-Find合并节点）
│   ├── timeStepper.h/.cpp      # 隐式时间积分器（PARDISO求解器）
│   ├── loadcontroller.h/.cpp   # 时变载荷控制（磁场、位移、摩擦等）
│   ├── setInput.h/.cpp/.tcc    # 输入解析（option.txt + inputdata.json）
│   ├── Option.h                # 泛型选项容器
│   ├── json.hpp                # nlohmann JSON 库（header-only）
│   ├── force/                  # 力模型（统一接口：computeFx / computeJx）
│   │   ├── inertialForce.*         # 惯性力
│   │   ├── externalGravityForce.*  # 重力
│   │   ├── elasticStretchingForce.* # 膜拉伸（StVK第一基本形式）
│   │   ├── elasticBendingForce.*   # 弯曲（StVK第二基本形式）
│   │   ├── dampingForce.*          # 粘性阻尼
│   │   ├── contactForce.*          # 地面接触 + 摩擦爬行
│   │   ├── magneticForce.*         # 磁力矩驱动
│   │   ├── hingeForce.*            # 折痕折叠刚度
│   │   └── pressForce.*           # 压力载荷
│   ├── inputdata/              # 输入数据结构定义
│   │   ├── Activation.h            # 时间激活区间
│   │   ├── ConnectionGroup.h       # 铰链/绑扎连接数据
│   │   ├── ContactGroup.h          # 地面接触数据
│   │   ├── LoadGroup.h             # 力/位移/速度载荷
│   │   ├── MagneticGroup.h         # 磁化三角形组
│   │   ├── RotationGroup.h         # 旋转约束（Rodrigues公式）
│   │   ├── Section.h               # 材料分区属性
│   │   └── outputGroup.h           # 输出请求
│   └── utils/
│       ├── eigenIncludes.h          # Eigen3 头文件聚合
│       └── GeometryUtils.h/.cpp     # 微分几何工具 + Union-Find
├── example/                    # 示例：磁力爬行机器人
│   ├── option.txt              # 仿真参数
│   └── inputdata.json          # 网格几何 + 边界条件
├── scripts/
│   └── plot3d_animation.py     # 3D动画生成脚本
└── FEM_scripts/
    └── Case1.py                # Abaqus FEM 对比验证脚本
```

## 依赖

| 依赖 | 用途 | 安装 |
|------|------|------|
| CMake >= 3.10 | 构建系统 | `sudo apt install cmake` |
| g++ (C++17) | 编译器 | `sudo apt install g++` |
| Eigen3 | 线性代数 | `sudo apt install libeigen3-dev` |
| Intel MKL | PARDISO稀疏求解器 | 见下方说明 |
| OpenMP | 多线程 | 随g++安装 |
| freeglut | OpenGL可视化 | `sudo apt install freeglut3-dev` |

### Intel MKL 安装

```bash
# 添加Intel oneAPI源
sudo mkdir -p /etc/apt/keyrings
wget -qO /tmp/intel-key.asc https://apt.repos.intel.com/intel-gpg-keys/GPG-PUB-KEY-INTEL-SW-PRODUCTS.PUB
sudo gpg --dearmor -o /etc/apt/keyrings/intel-oneapi.gpg /tmp/intel-key.asc
echo "deb [signed-by=/etc/apt/keyrings/intel-oneapi.gpg] https://apt.repos.intel.com/oneapi all main" | sudo tee /etc/apt/sources.list.d/oneAPI.list
sudo apt update

# 安装MKL开发包
sudo apt install intel-oneapi-mkl-devel
```

## 构建与运行

```bash
# 构建
mkdir build && cd build
cmake ..
make -j$(nproc)

# 运行仿真（headless模式）
./origami_robot ../example

# 运行仿真（OpenGL可视化，需设 render 1）
./origami_robot ../example
```

输出文件将写入 `example/output/simDiscretePlate.txt`。

## 生成3D动画

```bash
# 先运行仿真生成输出数据，然后：
pip install matplotlib numpy
sudo apt install ffmpeg

python3 scripts/plot3d_animation.py example
```

视频输出在 `example/output/crawl_animation.mp4`。

## 仿真参数说明（option.txt）

| 参数 | 默认值 | 说明 |
|------|--------|------|
| `render` | 0 | 1=OpenGL可视化, 0=headless |
| `saveData` | 1 | 是否保存输出 |
| `totalTime` | 55 | 仿真总时长（秒） |
| `deltaTime` | 0.1 | 时间步长 |
| `plotStep` | 5 | 每N步输出一次 |
| `YoungM` | 1e6 | 杨氏模量 |
| `Possion` | 0.0 | 泊松比 |
| `thickness` | 0.02 | 壳厚度 |
| `density` | 100.0 | 密度 |
| `stol` | 1e-4 | Newton相对容差 |
| `forceTol` | 1e-4 | Newton力残差容差 |
| `maxIter` | 100 | Newton最大迭代次数 |
| `viscosity` | 0.2 | 阻尼系数 |
| `Hingestiffness` | 1e2 | 铰链折叠刚度 |
| `hingeConstitutive` | 1 | 构造式铰链模型（防止网格翻转） |
| `BaVec` | 0 400 0 | 外部磁场方向与幅值 |
| `gVector` | 0 0 -10 | 重力加速度 |
| `dBar` | 0.1 | 接触检测距离 |
| `mu` | 1e-2 | 摩擦系数 |
| `contactstiffness` | 1e5 | 接触惩罚刚度 |

## 算法原理

### 离散壳体理论

采用 St. Venant-Kirchhoff (StVK) 本构模型，在三角网格上离散化：

- **膜拉伸能量**：对比当前与参考构型的第一基本形式（度量张量），计算 StVK 应变能
- **弯曲能量**：对比当前与参考构型的第二基本形式（曲率张量），使用离散二面角公式，对18个DOF计算解析Hessian

### 铰链折痕力学

折痕是折纸区别于一般壳体的关键：
- 铰链弹簧能 `E = 0.5 * K * (θ - θ̄)² * L`
- 构造式模型在 θ→0 和 θ→2π 处刚度趋于无穷，防止网格翻转

### 磁力驱动

磁化三角形的剩磁 Br 分解为切平面逆变分量，与外部振荡磁场 B_ext 交互产生力矩。

### 接触与摩擦爬行

- 对数惩罚势垒防止地面穿透
- 各向异性库仑摩擦实现定向爬行：折叠相位抓地，展开相位滑行

### 时间积分

隐式欧拉法 + Newton-Raphson迭代，Intel MKL PARDISO稀疏直接求解线性化系统。

## 示例结果：磁力爬行机器人

1649节点、2208三角形、672铰链的折纸结构，在振荡磁场驱动下以 ~0.035/s 的平均速度沿 -x 方向爬行，55秒内爬行距离约1.9。

## 参考文献

- Huang et al., "Highly Dynamic Shape Morphing of Compliant Origami Structures via Magneto-Active Elastomeric Hinges", 2019
