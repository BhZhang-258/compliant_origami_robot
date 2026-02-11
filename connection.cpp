#include "connection.h"

connection::connection(elasticPlate &m_plate,  const std::vector<ConnectionGroup>& m_ConnectionGroup)
{
    plate = &m_plate;
    

    setupHingeConnection(m_ConnectionGroup);
    setupTieConnection(m_ConnectionGroup);

    nhinges = m_hinges.size();
    nties = m_ties.size();
    
    theta = VectorXd::Zero(nhinges);
    for (int i = 0; i < m_hinges.size(); ++i)
    {
        theta(i) = m_hinges[i].theta_bar ;
        // std::cerr << "theta" << i  << "\t" << theta(i) << std::endl;
    }
        
        
    
}

connection::~connection()
{
    ;
}
void connection::setTimeStepper(timeStepper &m_stepper)
{
    stepper = &m_stepper;
}


void connection::setupHingeConnection(const std::vector<ConnectionGroup>& m_ConnectionGroup)
{
    int c = 0;
    for (const auto& group : m_ConnectionGroup){
        if (group.connectionType != "hinge") continue;

        double k = group.Hingestiffness;
        for (const auto& pair : group.connectPair)
        {
            
            Hinge hinge;

            hinge.HingeEdge = pair;
            int Face1 = plate->edgeFace(pair(0),0);
            int Face2 = plate->edgeFace(pair(1),0);

            hinge.tri1_Index = Face1;
            hinge.tri2_Index = Face2;

            int opp1 = plate->edgeOppositeVertex(pair(0),0);
            int opp2 = plate->edgeOppositeVertex(pair(1),0);

            Vector3i tri1Vert = plate->F.row(Face1);
            Vector3i tri2Vert = plate->F.row(Face2);

            // Reorder for hinge element (opp1, next in Hinge egde, nextnext) 
            
            // Find index of opp1
            int idx1 = -1;
            for (int i = 0; i < 3; i++) {
                if (tri1Vert(i) == opp1) {
                    idx1 = i;
                    // 加一个basedirection 的记录
                    hinge.base_direction_1 = i  % 3;
                    break;
                }
            }
            if (idx1 == -1) {
                std::cerr << "Error: opp1 not found in tri1Vert" << std::endl;
            }

            int idx2 = -1;
            for (int i = 0; i < 3; i++) {
                if (tri2Vert(i) == opp2) {
                    idx2 = i;
                    //
                    hinge.base_direction_2 = i  % 3;
                    break;
                }
            }
            if (idx2 == -1) {
                std::cerr << "Error: opp2 not found in tri2Vert" << std::endl;
            }

            // Space hingeVert to 6 entries: 0–2 from tri1, 3–5 from tri2
            VectorXi HingeVert6(6);

            HingeVert6(0) = tri1Vert(idx1);
            HingeVert6(1) = tri1Vert((idx1 + 1) % 3);
            HingeVert6(2) = tri1Vert((idx1 + 2) % 3);

            HingeVert6(3) = tri2Vert(idx2);
            HingeVert6(4) = tri2Vert((idx2 + 1) % 3);
            HingeVert6(5) = tri2Vert((idx2 + 2) % 3);

            hinge.HingeVert = HingeVert6;

            VectorXi arrayIndex(18);
            int idx = 0;
            for (int node : HingeVert6) {
                int base = node * 3;  // 每个节点3自由度 (ux, uy, uz)

                arrayIndex(idx++) = base;
                arrayIndex(idx++) = base + 1;
                arrayIndex(idx++) = base + 2;
            }
            hinge.arrayIndex = arrayIndex;

            hinge.K_hinge = k;

            Vector3d p1 = plate->getVertex(hinge.HingeVert(0));
            Vector3d p2 = plate->getVertex(hinge.HingeVert(1));
            Vector3d p3 = plate->getVertex(hinge.HingeVert(2));
            Vector3d q1 = plate->getVertex(hinge.HingeVert(3));
            Vector3d q2 = plate->getVertex(hinge.HingeVert(4));
            Vector3d q3 = plate->getVertex(hinge.HingeVert(5));

            // std::cerr << hinge.HingeVert.transpose() << std::endl;
            // std::cerr << "p1 \t" << p1.transpose() << std::endl;
            // std::cerr << "p2 \t" << p2.transpose() << std::endl;
            // std::cerr << "p3 \t" << p3.transpose() << std::endl;
            // std::cerr << "q1 \t" << q1.transpose() << std::endl;
            // std::cerr << "q2 \t" << q2.transpose() << std::endl;
            // std::cerr << "q3 \t" << q3.transpose() << std::endl;

            // (Vert 1 in edge, Vert 2 in edge, Vert 3 opp in local face, Vert 4 in neighbor face
            double theta1 = Geometry::edgeTheta(p2, p3, p1, q1);
            double theta2 = Geometry::edgeTheta(q2, q3, q1, p1);

            hinge.theta_bar = theta1 ;   
            hinge.signTri(0) = 1;       

            double eps = 1e-8;  
            int s1 = (theta1 > eps) ? 1 : (theta1 < -eps ? -1 : 0);
            int s2 = (theta2 > eps) ? 1 : (theta2 < -eps ? -1 : 0);

            if (s1 == s2) {
                hinge.signTri(1) = 1;
            } else {
                hinge.signTri(1) = -1;
                // std::cerr << "have to flip sign for hinge " << c << std::endl;
            }
            

            if (std::abs(std::abs(theta1) - std::abs(theta2)) > 1e-6) {
                std::cerr << "[Warning] Hinge angle mismatch: "
                << "theta1 = " << theta1 << ", theta2 = " << theta2 
                << "  (Expected theta2 ≈ -theta1)" << std::endl;
            }
            
            // std::cerr << "theta_bar" <<hinge.theta_bar <<  std::endl;

            // std::cerr << hinge.HingeVert.transpose() << std::endl;
            
            m_hinges.push_back(hinge);
            
            
        }
    }
    
    
}

void connection::setupTieConnection(const std::vector<ConnectionGroup>& m_ConnectionGroup)
{
    int c = 0;
    for (const auto& group : m_ConnectionGroup){
        if (group.connectionType != "tie") continue;

        
        for (const auto& pair : group.connectPair)
        {
            
            Hinge tie;

            tie.HingeEdge = pair;
            int Face1 = plate->edgeFace(pair(0),0);
            int Face2 = plate->edgeFace(pair(1),0);

            tie.tri1_Index = Face1;
            tie.tri2_Index = Face2;

            int opp1 = plate->edgeOppositeVertex(pair(0),0);
            int opp2 = plate->edgeOppositeVertex(pair(1),0);

            Vector3i tri1Vert = plate->F.row(Face1);
            Vector3i tri2Vert = plate->F.row(Face2);

            
            
            m_ties.push_back(tie);
            
            
        }
    }
    
    
}



void connection::MergeNodeConditions()
{
    int numNodes = plate->nv;  
    Geometry::UnionFind uf(numNodes);

    //hinge
    for(int i = 0; i < nhinges; i++)
    {
        Hinge hinge = m_hinges[i];

        Vector2i mNodeList, sNodeList;

        for(int j = 0; j < 2; j++)
        {
            mNodeList(j) = plate->edgeVertex(hinge.HingeEdge[0], j);
            sNodeList(j) = plate->edgeVertex(hinge.HingeEdge[1], j);
        }

        for(int j = 0; j < 2; j++)
        {
            int mNode = mNodeList(j);
            int sNode = -1;

            Vector3d mPos = plate->getVertex(mNode);

            for (int jj = 0; jj < 2; jj++)
            {
                Vector3d sPos = plate->getVertex(sNodeList(jj));
                double dist = (mPos - sPos).norm();
                double eps = 1e-6;
                if (dist < eps) {
                    sNode = sNodeList(jj);
                    break;  // 找到匹配就退出
                }
            }

            if (sNode == -1)
                std::cerr << "[Warning] master/slave node mismatch " 
                        << i << std::endl;
            else
                uf.unite(mNode, sNode);  // 加入 union-find
        }
    }
    // tie
    for(int i = 0; i < nties; i++)
    {
        Hinge hinge = m_ties[i];

        Vector2i mNodeList, sNodeList;

        for(int j = 0; j < 2; j++)
        {
            mNodeList(j) = plate->edgeVertex(hinge.HingeEdge[0], j);
            sNodeList(j) = plate->edgeVertex(hinge.HingeEdge[1], j);
        }

        for(int j = 0; j < 2; j++)
        {
            int mNode = mNodeList(j);
            int sNode = -1;

            Vector3d mPos = plate->getVertex(mNode);

            for (int jj = 0; jj < 2; jj++)
            {
                Vector3d sPos = plate->getVertex(sNodeList(jj));
                double dist = (mPos - sPos).norm();
                double eps = 1e-6;
                if (dist < eps) {
                    sNode = sNodeList(jj);
                    break;  // 找到匹配就退出
                }
            }

            if (sNode == -1)
                std::cerr << "[Warning] master/slave node mismatch " 
                        << i << std::endl;
            else
                uf.unite(mNode, sNode);  // 加入 union-find
        }
    }


    //  master/slave map
    slaveToMasterMap = VectorXi::Constant(numNodes, -1);

    for (int node = 0; node < numNodes; node++)
    {
        int master = uf.find(node);
        slaveToMasterMap[node] = master;
    }
}

void connection::updateHingeState(VectorXd m_motion)
{
    if (m_motion.size() != nhinges)
    {
        std::cerr << "Error: Extra Motion vector size does not match number of hinges." << std::endl;
        return;
    }
    for (int c=0; c < nhinges; c++)
	{
		theta[c] -= m_motion[c];
	}
}

void connection::setThetaBar(double m_thetaBar,int k)
{
    m_hinges[k].theta_bar = m_thetaBar;
}