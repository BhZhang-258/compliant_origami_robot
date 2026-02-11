#ifndef GEOMETRYUTILS_H
#define GEOMETRYUTILS_H

#include "utils/eigenIncludes.h"
#include <optional>

#include "mkl_pardiso.h"
#include "mkl_types.h"
#include "mkl_spblas.h"

namespace Geometry 
{

    class sFFinformation
    {
    public:
        
        Eigen::Vector3d vertices[3];
        // 
        std::optional<Eigen::Vector3d> adjVertices[3];

        // 
        std::optional<Eigen::Vector3d> virtual_normal[3];

        // 构造函数
        sFFinformation(
            const Eigen::Vector3d& v0,
            const Eigen::Vector3d& v1,
            const Eigen::Vector3d& v2)
        {
            vertices[0] = v0;
            vertices[1] = v1;
            vertices[2] = v2;
        }

        void setupAdjVertex(int idx , Vector3d adjVertex) {
            adjVertices[idx] = adjVertex;
        }

        void setupVirtualNormal(int idx , Vector3d normal) {
            virtual_normal[idx] = normal;
        }

        // 获取主三角形顶点，idx = 0,1,2
        const Eigen::Vector3d& getVertex(int idx) const {
            return vertices[idx];
        }

        // 获取邻面顶点，idx = 0,1,2
        const Eigen::Vector3d& getAdjVertex(int idx) const {
            return adjVertices[idx].value();
        }

        const Eigen::Vector3d& getVirtualNormal(int idx) const {
            return virtual_normal[idx].value();
        }


        // 判断是否边界
        bool isInner(int idx) const {
            return adjVertices[idx].has_value();
        }

        bool isVirtualNormal(int idx) const {
            return virtual_normal[idx].has_value();
        }
    };
    
    void place3(MatrixXd& M, int bi, int bj, Matrix3d B);

    Vector3d faceNormal(
            const Vector3d& qi0,
            const Vector3d& qi1,
            const Vector3d& qi2,
            Matrix<double, 3, 9>* derivative = nullptr,
            std::vector<Matrix<double, 9, 9> >* hessian = nullptr);

    double edgeTheta(const Vector3d &edge1,const  Vector3d &edge2,
					 const Vector3d &opp,  const  Vector3d &oppfaceVert, 
                	 Matrix<double, 1, 12>* derivative = nullptr,
					 Matrix<double, 12, 12> * hessian = nullptr);

    double angle(const Eigen::Vector3d& v, const Eigen::Vector3d& w,
                 const Eigen::Vector3d& axis, 
                 Eigen::Matrix<double,1,9>* derivative = nullptr,
                 Eigen::Matrix<double,9,9>* hessian = nullptr);
    
    double triangleAltitude(const Vector3d& q0, const Vector3d& q1, const Vector3d& q2,
                        Eigen::Matrix<double, 1, 9>* derivative= nullptr,
                        Eigen::Matrix<double, 9, 9>* hessian= nullptr);
    
    Matrix3d crossMat(Vector3d a);
    Eigen::Matrix3d crossMatrix(Eigen::Vector3d v);

    Eigen::Matrix2d  firstFundamentalForm(const Vector3d &vi, const Vector3d &vj, const Vector3d &vk,
                    Matrix<double, 4, 9>* derivative,
                    std::vector <Eigen::Matrix<double, 9, 9> >* hessian);

    Matrix2d secondFundamentalForm(
            const sFFinformation &sFFinf,
            Matrix<double, 4, 18>* derivative,
            std::vector<Matrix<double, 18, 18> >* hessian);

    Vector3d secondFundamentalFormEntries(
            const sFFinformation &sFFinf,
            Matrix<double, 3, 18>* derivative,
            std::vector<Matrix<double, 18, 18> >* hessian);


    //
    template <int N>
    void reorderMatrix(std::array<int, N> idx,
                    Eigen::Matrix<double, 1, N> *derivative, 
                    Eigen::Matrix<double, N, N> *hessian)
    {
        if (derivative)
        {
            Eigen::Matrix<double, 1, N> oldDeriv = *derivative;
            for (int i = 0; i < N; i++)
            {
                (*derivative)(0, idx[i]) = oldDeriv(0, i);
            }
        }

        if (hessian)
        {
            Eigen::Matrix<double, N, N> oldHess = *hessian;
            for (int i = 0; i < N; i++)
            {
                for (int j = 0; j < N; j++)
                {
                    (*hessian)(idx[i], idx[j]) = oldHess(i, j);
                }
            }
        }

    }


class UnionFind {
public:
    std::vector<int> parent;

    UnionFind(int n) { 
        parent.resize(n);
        for(int i = 0; i < n; i++) parent[i] = i;
    }

    int find(int x) {
        if (parent[x] != x)
            parent[x] = find(parent[x]);
        return parent[x];
    }

    void unite(int x, int y) {
        int rx = find(x);
        int ry = find(y);
        if (rx != ry) {
            
            if (rx < ry) parent[ry] = rx;
            else parent[rx] = ry;
        }
    }
};
    

}

#endif