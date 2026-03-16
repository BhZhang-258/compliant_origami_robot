# -*- coding: utf-8 -*-
"""
Benchmark simulation of mechanical tests on finite tessellations of Miura origami
Written by: Xuwen Li

Please run the following codes in Abaqus/CAE using File > Run script and select this python file,
or run in ABAQUS command by typing: abaqus cae noGUI=detailedMiura.py
Results are recorded in the text file detailedProp.txt
"""

from abaqus import *
import testUtils
testUtils.setBackwardCompatibility()
from abaqusConstants import *
from caeModules import *
import sketch
import part
from regionToolset import*
import load
from shutil import *
from odbAccess import *
import assembly
from shutil import copyfile
import os.path
import time
import numpy as np
import math

tol = 1e-4
foldAngles = np.array([ 180. - 35.6])#
angle = foldAngles[0]
creaseStiffnesses = np.array([0, 1.0e-1, 1.0])
# creaseStiffnesses = np.array([1.0e3])
meshNum = 20
h = 0.01

# #
properties = ['Case1']#  # 仅保留 Ex 作为加载类型，便于学习与快速测试
xDisp = 1.0
for Kcr in creaseStiffnesses:
    for angle in foldAngles:
        modelName = 'thetaKcr'
        modelid = 'theta'+str(angle).replace(".","_")+'noBC'
        
        JobName = modelid
        
        ## Draw a sketch for each part
        theta=np.pi*angle/180 #fold angle
        numx = 2
        numy = 1
        
        a = 1
        
        meshSize = 1.0/meshNum*a
        S = a*np.cos(theta/2)
        V = a
        H = a*np.sin(theta/2)
        x = np.tile(S*np.arange(0,numx+1,step=1),(numy+1,1))
        y = np.tile(V*np.arange(numy+1), (numx + 1, 1)).T
        
        z = np.zeros_like(x)
        z[:, 1::2] = H
        
        NODE = np.column_stack((x.reshape(-1, order='F'), y.reshape(-1, order='F'), z.reshape(-1, order='F')))
        Node_idx = np.transpose(np.reshape(np.arange(NODE.shape[0]), x.shape))
        x = NODE[:,0]
        y = NODE[:,1]
        z = NODE[:,2]
        # Define crease stiffness
        # Number of node per crease
        nnpc = int(a/meshSize + 1)
        # Stiffness of the crease averaged over each node
        jStiffness = np.divide(Kcr, nnpc)
        # Append filenames with the crease stiffness
        HStiffness = modelid
        # Low stiffness for the unit strain displacement field
        UjStiffness = np.divide(1e-7, nnpc)
        UHStiffness = modelid
        m = mdb.Model(name = modelName)
        a = m.rootAssembly
        ## Material properties
        m.Material(name='Mylar')
        m.materials['Mylar'].Elastic(table=((1.0e6, 0), ))
        m.HomogeneousShellSection(name='Section1',
                                  material='Mylar',
                                  thickness=h)
        BDRY = np.zeros((2 * numx + 2 * numy, 2), dtype=int)
        Lbdry = Node_idx[:, 0]
        Rbdry = Node_idx[:, -1]
        Bbdry = Node_idx[0, :]
        Tbdry = Node_idx[-1, :]
        
        # Specify boundary
        count = 0
        BDRY[count:count + len(Lbdry) - 1, :] = np.column_stack((Lbdry[:-1], Lbdry[1:]))
        count += len(Lbdry) - 1
        BDRY[count:count + len(Bbdry) - 1, :] = np.column_stack((Bbdry[:-1], Bbdry[1:]))
        count += len(Bbdry) - 1
        BDRY[count:count + len(Rbdry) - 1, :] = np.column_stack((Rbdry[:-1], Rbdry[1:]))
        count += len(Rbdry) - 1
        BDRY[count:count + len(Tbdry) - 1, :] = np.column_stack((Tbdry[:-1], Tbdry[1:]))
        count += len(Tbdry) - 1
        BDRY = BDRY.flatten()

        k = 0
        PANEL = [None] * (numx * numy)
        connect = {} # Node connectivity
        for j in range(numy):
            for i in range(numx):
                n1 = (i) * (numy + 1) + j
                n2 = (i + 1) * (numy + 1) + j
                PANEL[k] = [n1, n2, n2 + 1, n1 + 1]
                connect[k] = [n1, n2, n2 + 1, n1 + 1, n1]
                k += 1
        # create parts
        edgeList = []
        for panel in connect.keys():
            p = m.Part(name='Panel'+str(panel), dimensionality=THREE_D, 
                    type=DEFORMABLE_BODY)
            p.ReferencePoint(point=(0.0, 0.0, 0.0))
            d1 = [0] * (np.max(np.concatenate(list(connect.values()))) + 1) #list of datum points defining vertices
            for n in connect[panel][0:-1]:
                d1[n]=p.DatumPointByCoordinate(coords=(x[n], y[n], z[n]))
            w = [0] * 4 #list of wires defining panel edges
            e=p.edges
            for n in range(len(connect[panel])-1):
                n1 = connect[panel][n]
                n2 = connect[panel][n+1]
                w[n]=p.WirePolyLine(points=((p.datums[d1[n1].id], p.datums[d1[n2].id]),), mergeType=IMPRINT, meshable=ON)
                edgeList.append([[n1,n2],panel])
            p.ShellLoft(loftsections=((e[0], ), (e[2], )), paths=((e[1], ), (e[3], )), 
                globalSmoothing=ON)
            ## Section
            p.SectionAssignment(region=Region(faces=p.faces), sectionName='Section1')
            ## Instance
            ins = a.Instance(name='panel_'+str(panel), part=p, dependent=OFF)
            ## Mesh
            elem_type = mesh.ElemType(elemCode=S4R)
            a.setElementType(regions=(ins.faces,), elemTypes=(elem_type,))
            a.seedEdgeBySize(edges=ins.edges, constraint=FIXED, size=meshSize)
            a.setMeshControls(regions=ins.faces, elemShape=TRI, allowMapped=ON, technique=FREE)
            a.generateMesh(regions=(ins,))
        
        ## Step
        m.StaticStep(name='Step-1', previous='Initial', nlgeom = ON,initialInc=0.01)
        m.StaticStep(name='Step-2', previous='Step-1', nlgeom = ON,initialInc=0.01)
        m.StaticStep(name='Step-3', previous='Step-2', nlgeom = ON,initialInc=0.01)
        
        # m.HistoryOutputRequest(name='H-Output-Connector',createStepName='Step-1',variables=('CU', 'CF'))
        # Create a node list
        nodeList = [] # n is the variable for all nodes in the unit cell
        nodeLabels = [] # Node labels of all nodes
        nseq = []
        for ins in a.instances.keys():
            for i in a.instances[ins].nodes:
                nodeList.append(i)
                nodeLabels.append((i.label,ins))
                
            nseq.append(a.instances[ins].nodes)
            
        N = len(nodeList) # Total number of nodes
        # Find the outer dimensions of the unit cell
        MinX = nodeList[0].coordinates[0]; MaxX = nodeList[0].coordinates[0];
        MinY = nodeList[0].coordinates[1]; MaxY = nodeList[0].coordinates[1];
        MinZ = nodeList[0].coordinates[2]; MaxZ = nodeList[0].coordinates[2];
        for i in range(0,N):
        
            c = nodeList[i].coordinates
        
            if c[0] < MinX:
                MinX = c[0]
            if c[0] > MaxX:
                MaxX = c[0]
        
            if c[1] < MinY:
                MinY = c[1]
            if c[1] > MaxY:
                MaxY = c[1]
        
            if c[2] < MinZ:
                MinZ = c[2]
            if c[2] > MaxZ:
                MaxZ = c[2]

        # Reference points
        # rp1 = a.ReferencePoint(point=(x_divs*2*S+1, 0.0, 0.0))
        rp1 = a.ReferencePoint(point=(2*S+0.1, 0.0, 0.0))
        # rp3 = a.ReferencePoint(point=(S*x_divs, L*x_divs, H/2.0))
        # Sets
        def findVertex(vertCoord):
            objList = []
            for ins in a.instances.keys():
                vert = a.instances[ins].vertices.getByBoundingBox(vertCoord[0]-10*tol,vertCoord[1]-10*tol,vertCoord[2]-H,
                                                                  vertCoord[0]+10*tol,vertCoord[1]+10*tol,vertCoord[2]+H)
                if vert:
                    objList = vert
                    break
            return(objList)
        a.Set(name='rp1', referencePoints=(a.referencePoints[rp1.id], ))
        # a.Set(name='rp2', referencePoints=(
        #     a.referencePoints[rp2.id], ))
        objList = []
        for ins in a.instances.keys():
            objList.append(a.instances[ins].edges.getByBoundingBox(-1,-1,-1,0,V,H))
        a.Set(edges=tuple(objList), name="lb")
        objList = []
        for ins in a.instances.keys():
            objList.append(a.instances[ins].edges.getByBoundingBox(2*S,0,0,2*S+1,V,H))
        a.Set(edges=tuple(objList), name="rb")
        objList = []
        for ins in a.instances.keys():
            objList.append(a.instances[ins].vertices.getByBoundingBox(S,0,0,S,V,H))
        a.Set(vertices=tuple(objList), name="top")
        
        objList = []
        for ins in a.instances.keys():
            objList.append(a.instances[ins].vertices.getByBoundingBox(0,0,0,0,0,0))
        a.Set(vertices=tuple(objList), name="leftbottom")

        objList = []
        for ins in a.instances.keys():
            objList.append(a.instances[ins].edges.getByBoundingBox(0,-1,0,S*2,0,H))
        a.Set(edges=tuple(objList), name="bottomEdge")
        
        # Surface
        # objList = []
        # for ins in a.instances.keys():
        #     objList.append(a.instances[ins].edges.getByBoundingBox(x_divs*2*S,0,0,x_divs*2*S+1,y_divs*2*L,H))
        # a.Surface(name='rb', side1Edges=tuple(objList))
        # Assign boundary conditions and loads
        
        # Equations
        m.Equation(name='rb', terms=((1.0, 'rb', 1), (-1.0, 'rp1', 
            1)))
        # BCs
        m.DisplacementBC(amplitude=UNSET, createStepName='Initial'
            , distributionType=UNIFORM, fieldName='', localCsys=None, name='lb', 
            region=a.sets['lb'], u1=SET, u2=SET, 
            u3=SET, ur1=UNSET, ur2=UNSET, ur3=UNSET)
        m.DisplacementBC(amplitude=UNSET, createStepName='Initial'
            , distributionType=UNIFORM, fieldName='', localCsys=None, name='rb0', 
            region=a.sets['rb'], u1=UNSET, u2=UNSET, 
            u3=SET, ur1=UNSET, ur2=UNSET, ur3=UNSET)
        m.DisplacementBC(amplitude=UNSET, createStepName='Step-1', 
            distributionType=UNIFORM, fieldName='', fixed=OFF, localCsys=None, name=
            'rb', region=a.sets['rp1'], u1=0.5*xDisp, u2=
            UNSET, u3=UNSET, ur1=UNSET, ur2=UNSET, ur3=UNSET)
        m.boundaryConditions['rb'].setValuesInStep(
                stepName='Step-2',
                u1=xDisp
            )   
        m.boundaryConditions['rb'].setValuesInStep(
                stepName='Step-3',
                u1=1.2*xDisp
            )     

            
            # m.HistoryOutputRequest(createStepName='Step-1', name=
            #     'H-Output-3', rebar=EXCLUDE, region=
            #     a.sets['rp2'], sectionPoints=DEFAULT, 
            #     variables=('U1', 'U2', 'RF1', 'RF2'))
            # for vertex in ['c','cx+','cx-','cy+','cy-','cbl','cbr','ctl','ctr']:
            #     m.FieldOutputRequest(name=vertex, 
            #         createStepName='Step-1', variables=('U', ), frequency=LAST_INCREMENT, 
            #         region=a.sets[vertex], sectionPoints=DEFAULT, position=NODES, rebar=EXCLUDE)
        
        
        
        
        ## Interaction: crease property assignment
        # Locate midpoints of the creases
        creasesRep = []
        for panel in connect.keys():
            for i in range(len(connect[panel]) - 1):
                creasesRep.append([connect[panel][i], connect[panel][i+1]])  #[n1,n2], [n2,n3], [n3,n4], [n4,n1]
        creasesRep = np.sort(np.array(creasesRep), axis=1) #升序排列边
        unique_elements, counts = np.unique(creasesRep,axis=0, return_counts=True)
        indices = np.where(counts > 1)[0] #重复边为折痕
        creases = unique_elements[indices]
        midpoints = []
        sprList = []
        crConn = {} #dictionary of creases with their connecting panels
        for c in creases:
              midpoints.append([0.5*(x[c[0]]+x[c[1]]),0.5*(y[c[0]]+y[c[1]]),0.5*(z[c[0]]+z[c[1]]),c])
              crConn[tuple(c)]=[]
        for mp in midpoints:
              for panel in connect.keys():
                  e = a.instances['panel_'+str(panel)].edges.findAt((mp[0:3],),printWarning=False)
                  
                  if len(e) > 0:
                      
                      a.Set(edges=e, name=str(mp[3])+'panel_'+str(panel)) # Create a set for the crease passing mp
                      print(f"Creating spring: {str(mp[3])+'panel_'+str(panel)}")
                      crConn[tuple(mp[3])].append(panel)
        for c in crConn.keys():
            crConn[c].sort() #sort the list of panels in ascending order
        #Find all nodes on the boundaries
        FrontN = []
        BackN = []
        TopN = []
        BottomN = []
        connList = []
        ## Assign connectors
        vertices = {}
        vertNum = np.setdiff1d(Node_idx.flatten(), BDRY)
        for vertex in vertNum:
            vertices[vertex] = []
        for vertex in vertices: 
            for panel in connect.keys():
                if vertex in connect[panel]:
                    vertices[vertex].append(panel)
            vertices[vertex].sort()# a list of panels connected to the vertex
            
        # Distance calculator
        def Distance(P,Q):
        
            Px = P[0]
            Qx = Q[0]
            
            Py = P[1]
            Qy = Q[1]
        
            Pz = P[2]
            Qz = Q[2]
        
            dist = math.sqrt((Px-Qx)**2 + (Py-Qy)**2 + (Pz-Qz)**2)
        
            return(dist)
        # Corresponding node detection: returns indices of nodes2 that match the original order of nodes1
        def corresponding_detector(nodes1,nodes2):
            length_nodes1 = len(nodes1)
            length_nodes2 = len(nodes2)
            record = [0] * length_nodes1
            D = np.zeros(length_nodes1)
        
            for i in range(0,length_nodes1):
        
                coordinates_nodes1 = nodes1[i][0:3]
        
                for j in range(0,length_nodes2):
        
                    coordinates_nodes2 = nodes2[j][0:3]
        
                    D[j] = Distance(coordinates_nodes1,coordinates_nodes2)
        
                record[i] = D.argmin() # Index of the matching node in nodes2
                
            return(record)
        # A function to assign torsional springs between corresponding nodes on coincident edges
        def springs(setName,xyplane):
            setName = str(np.array(setName))
            panelA = 'panel_'+str(crConn[c][0])
            panelB = 'panel_'+str(crConn[c][1])
            # Nodes on edges a and b
            nodes_a = a.sets[setName+panelA].nodes
            nodes_b = a.sets[setName+panelB].nodes
            node_num = len(nodes_a)
            
            # Coordinates of the nodes
            coord_a = np.zeros((node_num,4))
            coord_b = np.zeros((node_num,4))
            
            # Record node coordinates and label. Nodes with the same label are not necessarily coincident.
            for ni in range (0,node_num):
                coord_a[ni][0:3] = nodes_a[ni].coordinates[0:3]
                coord_a[ni][3] = ni     
                coord_b[ni][0:3] = nodes_b[ni].coordinates[0:3]
                coord_b[ni][3] = ni
            record = corresponding_detector(coord_a,coord_b)
            coord_b = [coord_b[i] for i in record]
            # Create a local coordinate system (x axis along hinge)
            ori = coord_a[0][0:3]
            xaxis = coord_a[-1][0:3]
            csy_loc = a.DatumCsysByThreePoints(origin=ori, point1=xaxis, point2=xyplane, name='csy_local'+setName+str(UjStiffness).replace(".","_"), 
                                                coordSysType=CARTESIAN)
            # Create a torsional spring for each pair of nodes
            for ni in range (node_num):
                # Check if a connector is needed
                assign = 1
                # Avoid conflict with PBC
                for n in c:
                    if n in BackN or n in BottomN:
                        bdist = Distance([x[n],y[n],z[n]],coord_a[ni][0:3]) 
                        if bdist < 0.01:
                            assign = 0
                #Avoid conflict at the vertices
                for vertex in vertices:
                    if vertex in c:
                        vdist = Distance([x[vertex],y[vertex],z[vertex]],coord_a[ni][0:3])
                        if vdist < 0.01:
                            if vertices[vertex][0] in crConn[c] and vertices[vertex][-1] in crConn[c]:
                                #skip the 4th connector assignment to avoid conflict
                                assign = 0
                if assign == 0: # No need for a connector
                    continue
                if assign == 1: # assign a connector to the node pair
                    springName = setName + str(ni) + panelA + panelB
                    id_a   = int(coord_a[ni][3]) # Node on edge a
                    id_b   = int(coord_b[ni][3]) # Corresponding node on edge b
                    sprList.append([nodes_a[id_a].instanceName+'N'+str(nodes_a[id_a].label), nodes_b[id_b].instanceName+'N'+str(nodes_b[id_b].label)])
                rgn1pair0=regionToolset.Region(nodes=nodes_a[id_a:(id_a+1)])
                rgn2pair0=regionToolset.Region(nodes=nodes_b[id_b:(id_b+1)])
                region=((rgn1pair0, rgn2pair0), )
                datum = a.datums[csy_loc.id]
                print(f"Creating spring: {springName}")
                a.engineeringFeatures.TwoPointSpringDashpot(
                    name=springName, regionPairs=region, axis=FIXED_DOF, dof1=4, 
                    dof2=4, orientation=datum, springBehavior=ON, 
                    springStiffness=UjStiffness, dashpotBehavior=OFF, 
                    dashpotCoefficient=0.0)
        # Locate a point not coincident to any hinges
        randpt = [0.,0.,-20.]
        UjStiffness = jStiffness
        ##
        # Find characteristic displacement fields
        ##
        def writeInp(text, inpList, lineNum):
            inpList.insert(lineNum, text+'\n')
            lineNum = lineNum + 1
            return(lineNum)
        def connCoord(setName,xyplane):
            setName = str(np.array(setName))
            for panelANum in range(len(crConn[c])-1):
                panelAstr = 'panel_'+str(crConn[c][panelANum])
                # Nodes on edges a and b
                nodes_a = a.sets[setName+panelAstr].nodes
                node_num = len(nodes_a)
                
                # Coordinates of the nodes
                coord_a = np.zeros((node_num,4))
                
                # Record node coordinates and label. Nodes with the same label are not necessarily coincident.
                for ni in range(0,node_num):
                    coord_a[ni][0:3] = nodes_a[ni].coordinates[0:3]
                    coord_a[ni][3] = ni     
                # Create a local coordinate system (x axis along hinge)
                ori = np.array(coord_a[0][0:3])
                xaxis = np.array(coord_a[-1][0:3])
                global endAss
                endAss = writeInp('*Orientation, name="csy_local'+setName+str(theta).replace(".","_")+'"',lines_comm,endAss)
                csysA = (xaxis-ori)/np.linalg.norm(xaxis-ori)
                csysB = (xyplane-ori)/np.linalg.norm(xyplane-ori)
                endAss = writeInp(str(csysA[0])+', '+str(csysA[1])+', '+str(csysA[2])+', '+str(csysB[0])+', '+str(csysB[1])+', '+str(csysB[2]),lines_comm,endAss)
                endAss = writeInp('1, 0.',lines_comm,endAss)
        # A function to assign connectors
        def user_joint(setName,joint_name,xyplane):#setName is the end nodes of the crease
            setName = str(np.array(setName))
            for panelANum in range(len(crConn[c])-1):
                panelAstr = 'panel_'+str(crConn[c][panelANum])
                panelA = crConn[c][panelANum]
                panelBstr = 'panel_'+str(crConn[c][panelANum+1])
                panelB = crConn[c][panelANum+1]
                # Nodes on edges a and b
                nodes_a = a.sets[setName+panelAstr].nodes
                nodes_b = a.sets[setName+panelBstr].nodes
                node_num = len(nodes_a)
                
                # Coordinates of the nodes
                coord_a = np.zeros((node_num,4))
                coord_b = np.zeros((node_num,4))
                
                # Record node coordinates and label. Nodes with the same label are not necessarily coincident.
                for ni in range(0,node_num):
                    coord_a[ni][0:3] = nodes_a[ni].coordinates[0:3]
                    coord_a[ni][3] = ni     
                    coord_b[ni][0:3] = nodes_b[ni].coordinates[0:3]
                    coord_b[ni][3] = ni
                # Sort the nodes in b according to their distances from a
                record = corresponding_detector(coord_a,coord_b)
                coord_b = [coord_b[i] for i in record]
                # Create a connector for each pair of nodes
                for ni in range(node_num):
                    # Check if a connector is needed
                    assign = 1
                    # Avoid conflict with PBC
                    for n in c:
                        for boundary in groupedBoundaries:
                            if n in Boundaries[boundary]['vertices']:
                                bdist = Distance([x[n],y[n],z[n]],coord_a[ni][0:3]) 
                                if bdist < 0.01:
                                    assign = 0
                    #Avoid conflict at the vertices
                    for vertex in vertices:
                        if vertex in c:
                            vdist = Distance([x[vertex],y[vertex],z[vertex]],coord_a[ni][0:3])
                            
                            if vdist < 0.01:
                                # print(vertex,vdist,vertices[vertex][0],vertices[vertex][-1],[panelA,panelB])
                                if vertices[vertex][0] in set([panelA,panelB]) and vertices[vertex][1] in set([panelA,panelB]):
                                    #skip the 4th connector assignment to avoid conflict
                                    assign = 0
                                    # print(vertex)
                    if assign == 0: # No need for a connector
                        continue
                    if assign == 1: # assign a connector to the node pair
                        id_a   = int(coord_a[ni][3]) # Node on edge a
                        id_b   = int(coord_b[ni][3]) # Corresponding node on edge b
                    # Create a set for the wire (actually its corresponing edge in the root assembly)
                    temp_name = setName+'-'+str(ni)+ panelAstr + panelBstr
                    global endAss
                    global eleNum
                    eleNum +=1
                    lines_comm.insert(endAss,'*Element, type=CONN3D2\n')
                    endAss +=1
                    lines_comm.insert(endAss,str(eleNum)+', '+nodes_a[id_a].instanceName+'.'+str(nodes_a[id_a].label)+', '+nodes_b[id_b].instanceName+'.'+str(nodes_b[id_b].label)+'\n')
                    endAss +=1
                    lines_comm.insert(endAss,'*Connector Section, elset="'+temp_name+'", behavior='+joint_name+'\n')
                    endAss +=1
                    lines_comm.insert(endAss,'Join, Revolute'+'\n')
                    endAss +=1
                    lines_comm.insert(endAss,'"'+'csy_local'+setName+str(theta).replace(".","_")+'",'+ '\n')
                    endAss +=1
        def createWire(setName):
            setName = str(np.array(setName))
            for panelANum in range(len(crConn[c])-1):
                panelAstr = 'panel_'+str(crConn[c][panelANum])
                panelA = crConn[c][panelANum]
                panelBstr = 'panel_'+str(crConn[c][panelANum+1])
                panelB = crConn[c][panelANum+1]
                # Nodes on edges a and b
                nodes_a = a.sets[setName+panelAstr].nodes
                nodes_b = a.sets[setName+panelBstr].nodes
                node_num = len(nodes_a)
                
                # Coordinates of the nodes
                coord_a = np.zeros((node_num,4))
                coord_b = np.zeros((node_num,4))
                
                # Record node coordinates and label. Nodes with the same label are not necessarily coincident.
                for ni in range(0,node_num):
                    coord_a[ni][0:3] = nodes_a[ni].coordinates[0:3]
                    coord_a[ni][3] = ni     
                    coord_b[ni][0:3] = nodes_b[ni].coordinates[0:3]
                    coord_b[ni][3] = ni
                # Sort the nodes in b according to their distances from a
                record = corresponding_detector(coord_a,coord_b)
                coord_b = [coord_b[i] for i in record]
                # Create a connector for each pair of nodes
                for ni in range(node_num):
                    # Check if a connector is needed
                    assign = 1
                    # Avoid conflict with PBC
                    for n in c:
                        for boundary in groupedBoundaries:
                            if n in Boundaries[boundary]['vertices']:
                                bdist = Distance([x[n],y[n],z[n]],coord_a[ni][0:3]) 
                                if bdist < 0.1:
                                    assign = 0
                    #Avoid conflict at the vertices
                    for vertex in vertices:
                        if vertex in c:
                            vdist = Distance([x[vertex],y[vertex],z[vertex]],coord_a[ni][0:3])
                            
                            if vdist < 0.1:
                                # print(vertex,vdist,vertices[vertex][0],vertices[vertex][-1],[panelA,panelB])
                                if vertices[vertex][0] in set([panelA,panelB]) and vertices[vertex][1] in set([panelA,panelB]):
                                    #skip the 4th connector assignment to avoid conflict
                                    assign = 0
                                    # print(vertex)
                    if assign == 0: # No need for a connector
                        continue
                    if assign == 1: # assign a connector to the node pair
                        id_a   = int(coord_a[ni][3]) # Node on edge a
                        id_b   = int(coord_b[ni][3]) # Corresponding node on edge b

                    # Create a set for the wire (actually its corresponing edge in the root assembly)
                    temp_name = setName+'-'+str(ni)+ panelAstr + panelBstr
                    global endAss
                    global eleNum
                    eleNum +=1
                    endAss = writeInp('*Nset, nset="'+temp_name+'", instance='+panelAstr,lines_comm,endAss)
                    endAss = writeInp(' '+str(nodes_a[id_a].label)+',',lines_comm,endAss)
                    endAss = writeInp('*Nset, nset="'+temp_name+'", instance='+panelBstr,lines_comm,endAss)
                    endAss = writeInp(' '+str(nodes_b[id_b].label)+',',lines_comm,endAss)
                    endAss = writeInp('*Elset, elset="'+temp_name+'"',lines_comm,endAss)
                    endAss = writeInp(' '+str(eleNum)+',',lines_comm,endAss)
            
        connList = []
        connSet = []
        # Put boundary mesh nodes into groups
        Boundaries = {'Back':{'nodes':[],'midpoints':[],'vertices':BackN,
                              'oppBoundary':'Front','latticeVector':np.array([2*S,0,0])},
                      'Bottom':{'nodes':[],'midpoints':[],'vertices':BottomN,
                                'oppBoundary':'Top','latticeVector':np.array([0,V,0])}}
        groupedBoundaries = Boundaries.keys()
        
        # # Output requests
        # m.FieldOutputRequest(name='F-Output-Connector0', 
        #         createStepName='Step-1',
        #         region=a.sets['[2 3]panel_0'], 
        #         variables=('CU', 'CF'))
        # m.FieldOutputRequest(name='F-Output-Connector1', 
        #         createStepName='Step-1',
        #         region=a.sets['[2 3]panel_1'],
        #         variables=('CU', 'CF'))
        
        # Input file
        InputFileName = JobName + '.inp'
        mdb.Job(name=JobName, model=modelName, description='', type=ANALYSIS, 
                atTime=None, waitMinutes=0, waitHours=0, queue=None, memory=90, 
                memoryUnits=PERCENTAGE, getMemoryFromAnalysis=True, 
                explicitPrecision=SINGLE, nodalOutputPrecision=SINGLE, echoPrint=OFF, 
                modelPrint=OFF, contactPrint=OFF, historyPrint=OFF, userSubroutine='', 
                scratch='', resultsFormat=ODB, 
                numDomains=1, activateLoadBalancing=False, multiprocessingMode=DEFAULT, 
                numCpus=1, numGPUs=0)
        mdb.jobs[JobName].writeInput(consistencyChecking=OFF)
        ##-----Wait and Read the Input File
        while not os.path.exists(InputFileName):
            time.sleep(10)
        if os.path.isfile(InputFileName):
            copyfile(InputFileName, JobName+'Conn.inp')
        else:
            raise ValueError("Input file is not generated yet!")
        k = open(InputFileName)
        lines_comm = k.readlines()
        for i in range(len(lines_comm) - 1, -1, -1):  # Iterate from the end
            if lines_comm[i] == '*End Instance\n':
                endAss = i + 2
                break
        k.close()
        
        # Connectors
        eleNum = 0
        for c in crConn.keys():
            user_joint(c,'RJY',randpt) 
        
        # Wires
        eleNum = 0
        for c in crConn.keys():
            createWire(c)

        for i in range(len(lines_comm) - 1, -1, -1):  # Iterate from the end
            if lines_comm[i] == '*End Assembly\n':
                endAss = i
                break
        # Connector coordinates
        for c in crConn.keys():
            connCoord(c,randpt) 
        # Define connector properties
        endAss += 1
        endAss = writeInp('*Connector Behavior, name=RJY',lines_comm,endAss)
        endAss = writeInp('*Connector Elasticity, component=4',lines_comm,endAss)
        endAss = writeInp(' '+str(jStiffness)+',',lines_comm,endAss)
        # Write inp file
        JobName = 'Kcr'+str(Kcr).replace(".","_")
        inptxt = open(JobName+'.inp', 'w+')
        for j in lines_comm:
            inptxt.write(j)
        inptxt.close()
        # Submit job
        mdb.JobFromInputFile(name=JobName, inputFileName=JobName+'.inp', type=ANALYSIS, atTime=None,
            waitMinutes=0, waitHours=0, queue=None, memory=90, memoryUnits=PERCENTAGE,
            getMemoryFromAnalysis=True, explicitPrecision=SINGLE, nodalOutputPrecision=SINGLE, 
            userSubroutine='', scratch='', resultsFormat=ODB, multiprocessingMode=DEFAULT,
            numCpus=4, numDomains=4, numGPUs=0)
        mdb.jobs[JobName].submit(consistencyChecking=OFF)
        mdb.jobs[JobName].waitForCompletion()
        
        
