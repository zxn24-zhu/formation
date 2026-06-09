#include "path_searching/dyn_a_star.h"

using namespace std;
using namespace Eigen;

AStar::~AStar()
{
    for (int i = 0; i < POOL_SIZE_(0); i++)
        for (int j = 0; j < POOL_SIZE_(1); j++)
            for (int k = 0; k < POOL_SIZE_(2); k++)
                delete GridNodeMap_[i][j][k];
}

void AStar::initGridMap(GridMap::Ptr occ_map, const Eigen::Vector3i pool_size)
{
    POOL_SIZE_ = pool_size;
    CENTER_IDX_ = pool_size / 2;

    GridNodeMap_ = new GridNodePtr **[POOL_SIZE_(0)];
    for (int i = 0; i < POOL_SIZE_(0); i++)
    {
        GridNodeMap_[i] = new GridNodePtr *[POOL_SIZE_(1)];
        for (int j = 0; j < POOL_SIZE_(1); j++)
        {
            GridNodeMap_[i][j] = new GridNodePtr[POOL_SIZE_(2)];
            for (int k = 0; k < POOL_SIZE_(2); k++)
            {
                GridNodeMap_[i][j][k] = new GridNode;
            }
        }
    }

    grid_map_ = occ_map;
}

double AStar::getDiagHeu(GridNodePtr node1, GridNodePtr node2)
{
    double dx = abs(node1->index(0) - node2->index(0));
    double dy = abs(node1->index(1) - node2->index(1));
    double dz = abs(node1->index(2) - node2->index(2));

    double h = 0.0;
    int diag = min(min(dx, dy), dz);
    dx -= diag;
    dy -= diag;
    dz -= diag;

    if (dx == 0)
    {
        h = 1.0 * sqrt(3.0) * diag + sqrt(2.0) * min(dy, dz) + 1.0 * abs(dy - dz);
    }
    if (dy == 0)
    {
        h = 1.0 * sqrt(3.0) * diag + sqrt(2.0) * min(dx, dz) + 1.0 * abs(dx - dz);
    }
    if (dz == 0)
    {
        h = 1.0 * sqrt(3.0) * diag + sqrt(2.0) * min(dx, dy) + 1.0 * abs(dx - dy);
    }
    return h;
}

double AStar::getManhHeu(GridNodePtr node1, GridNodePtr node2)
{
    double dx = abs(node1->index(0) - node2->index(0));
    double dy = abs(node1->index(1) - node2->index(1));
    double dz = abs(node1->index(2) - node2->index(2));

    return dx + dy + dz;
}
double AStar::getDiagHeu_2D(GridNodePtr node1, GridNodePtr node2)
{
    double dx = abs(node1->index(0) - node2->index(0));
    double dy = abs(node1->index(1) - node2->index(1));
    
    // 2D八方向对角距离公式：对角线移动成本√2，直线移动成本1
    double diag = min(dx, dy);
    double straight = abs(dx - dy);
    return diag * sqrt(2.0) + straight;
}
double AStar::getEuclHeu(GridNodePtr node1, GridNodePtr node2)
{
    return (node2->index - node1->index).norm();
}

vector<GridNodePtr> AStar::retrievePath(GridNodePtr current)
{
    vector<GridNodePtr> path;
    path.push_back(current);

    while (current->cameFrom != NULL)
    {
        current = current->cameFrom;
        path.push_back(current);
    }

    return path;
}

bool AStar::ConvertToIndexAndAdjustStartEndPoints(Vector3d start_pt, Vector3d end_pt, Vector3i &start_idx, Vector3i &end_idx)
{
    if (!Coord2Index(start_pt, start_idx) || !Coord2Index(end_pt, end_idx))
        return false;

    int occ;
    if (checkOccupancy(Index2Coord(start_idx)))
    {
        // ROS_WARN("Start point is insdide an obstacle.");
        do
        {
            start_pt = (start_pt - end_pt).normalized() * step_size_ + start_pt;
            // cout << "start_pt=" << start_pt.transpose() << endl;
            if (!Coord2Index(start_pt, start_idx))
            {
                return false;
            }

            occ = checkOccupancy(Index2Coord(start_idx));
            if (occ == -1)
            {
                ROS_WARN("[Astar] Start point outside the map region.");
                return false;
            }
        } while (occ);
    }

    if (checkOccupancy(Index2Coord(end_idx)))
    {
        // ROS_WARN("End point is insdide an obstacle.");
        do
        {
            end_pt = (end_pt - start_pt).normalized() * step_size_ + end_pt;
            // cout << "end_pt=" << end_pt.transpose() << endl;
            if (!Coord2Index(end_pt, end_idx))
            {
                return false;
            }

            occ = checkOccupancy(Index2Coord(start_idx));
            if (occ == -1)
            {
                ROS_WARN("[Astar] End point outside the map region.");
                return false;
            }
        } while (checkOccupancy(Index2Coord(end_idx)));
    }

    return true;
}
bool AStar::ConvertToIndexAndAdjustStartEndPoints_2D(Vector3d start_pt, Vector3d end_pt, Vector3i &start_idx, Vector3i &end_idx)
{
    if (!Coord2Index_GLOBAL(start_pt, start_idx) || !Coord2Index_GLOBAL(end_pt, end_idx))
        return false;

    int occ;
    if (checkOccupancy(Index2Coord_GLOBAL(start_idx)))
    {
        // ROS_WARN("Start point is insdide an obstacle.");
        do
        {
            start_pt = (start_pt - end_pt).normalized() * step_size_ + start_pt;
            // cout << "start_pt=" << start_pt.transpose() << endl;
            if (!Coord2Index_GLOBAL(start_pt, start_idx))
            {
                return false;
            }

            occ = checkOccupancy(Index2Coord_GLOBAL(start_idx));
            if (occ == -1)
            {
                ROS_WARN("[Astar] Start point outside the map region.");
                return false;
            }
        } while (occ);
    }

    if (checkOccupancy(Index2Coord_GLOBAL(end_idx)))
    {
        // ROS_WARN("End point is insdide an obstacle.");
        do
        {
            end_pt = (end_pt - start_pt).normalized() * step_size_ + end_pt;
            // cout << "end_pt=" << end_pt.transpose() << endl;
            if (!Coord2Index_GLOBAL(end_pt, end_idx))
            {
                return false;
            }

            occ = checkOccupancy(Index2Coord_GLOBAL(end_idx));
            if (occ == -1)
            {
                ROS_WARN("[Astar] End point outside the map region.");
                return false;
            }
        } while (checkOccupancy(Index2Coord_GLOBAL(end_idx)));
    }
    start_idx.z() = 0;
    end_idx.z() = 0;
    return true;
}
ASTAR_RET AStar::AstarSearch(const double step_size, Vector3d start_pt, Vector3d end_pt)
{
    ros::Time time_1 = ros::Time::now();
    ++rounds_;

    step_size_ = step_size;
    inv_step_size_ = 1 / step_size;
    center_ = (start_pt + end_pt) / 2;

    Vector3i start_idx, end_idx;
    if (!ConvertToIndexAndAdjustStartEndPoints(start_pt, end_pt, start_idx, end_idx))
    {
        ROS_ERROR("Unable to handle the initial or end point, force return!");
        return ASTAR_RET::INIT_ERR;
    }

    // if ( start_pt(0) > -1 && start_pt(0) < 0 )
    //     cout << "start_pt=" << start_pt.transpose() << " end_pt=" << end_pt.transpose() << endl;

    GridNodePtr startPtr = GridNodeMap_[start_idx(0)][start_idx(1)][start_idx(2)];
    GridNodePtr endPtr = GridNodeMap_[end_idx(0)][end_idx(1)][end_idx(2)];

    std::priority_queue<GridNodePtr, std::vector<GridNodePtr>, NodeComparator> empty;
    openSet_.swap(empty);

    GridNodePtr neighborPtr = NULL;
    GridNodePtr current = NULL;

    endPtr->index = end_idx;

    startPtr->index = start_idx;
    startPtr->rounds = rounds_;
    startPtr->gScore = 0;
    startPtr->fScore = getHeu(startPtr, endPtr);
    startPtr->state = GridNode::OPENSET; //put start node in open set
    startPtr->cameFrom = NULL;
    openSet_.push(startPtr); //put start in open set

    double tentative_gScore;

    int num_iter = 0;
    while (!openSet_.empty())
    {
        num_iter++;
        current = openSet_.top();
        openSet_.pop();

        // if ( num_iter < 10000 )
        //     cout << "current=" << current->index.transpose() << endl;

        if (current->index(0) == endPtr->index(0) && current->index(1) == endPtr->index(1) && current->index(2) == endPtr->index(2))
        {
            // ros::Time time_2 = ros::Time::now();
            // printf("\033[34mA star iter:%d, time:%.3f\033[0m\n",num_iter, (time_2 - time_1).toSec()*1000);
            // if((time_2 - time_1).toSec() > 0.1)
            //     ROS_WARN("Time consume in A star path finding is %f", (time_2 - time_1).toSec() );
            gridPath_ = retrievePath(current);
            return ASTAR_RET::SUCCESS;
        }
        current->state = GridNode::CLOSEDSET; //move current node from open set to closed set.

        for (int dx = -1; dx <= 1; dx++)
            for (int dy = -1; dy <= 1; dy++)
                for (int dz = -1; dz <= 1; dz++)
                {
                    if (dx == 0 && dy == 0 && dz == 0)
                        continue;

                    Vector3i neighborIdx;
                    neighborIdx(0) = (current->index)(0) + dx;
                    neighborIdx(1) = (current->index)(1) + dy;
                    neighborIdx(2) = (current->index)(2) + dz;

                    if (neighborIdx(0) < 1 || neighborIdx(0) >= POOL_SIZE_(0) - 1 || neighborIdx(1) < 1 || neighborIdx(1) >= POOL_SIZE_(1) - 1 || neighborIdx(2) < 1 || neighborIdx(2) >= POOL_SIZE_(2) - 1)
                    {
                        continue;
                    }

                    neighborPtr = GridNodeMap_[neighborIdx(0)][neighborIdx(1)][neighborIdx(2)];
                    neighborPtr->index = neighborIdx;

                    bool flag_explored = neighborPtr->rounds == rounds_;

                    if (flag_explored && neighborPtr->state == GridNode::CLOSEDSET)
                    {
                        continue; //in closed set.
                    }

                    neighborPtr->rounds = rounds_;

                    if (checkOccupancy(Index2Coord(neighborPtr->index)))
                    {
                        continue;
                    }

                    double static_cost = sqrt(dx * dx + dy * dy + dz * dz);
                    tentative_gScore = current->gScore + static_cost;

                    if (!flag_explored)
                    {
                        //discover a new node
                        neighborPtr->state = GridNode::OPENSET;
                        neighborPtr->cameFrom = current;
                        neighborPtr->gScore = tentative_gScore;
                        neighborPtr->fScore = tentative_gScore + getHeu(neighborPtr, endPtr);
                        openSet_.push(neighborPtr); //put neighbor in open set and record it.
                    }
                    else if (tentative_gScore < neighborPtr->gScore)
                    { //in open set and need update
                        neighborPtr->cameFrom = current;
                        neighborPtr->gScore = tentative_gScore;
                        neighborPtr->fScore = tentative_gScore + getHeu(neighborPtr, endPtr);
                    }
                }
        ros::Time time_2 = ros::Time::now();
        if ((time_2 - time_1).toSec() > 0.2)
        {
            ROS_WARN("Failed in A star path searching !!! 0.2 seconds time limit exceeded.");
            return ASTAR_RET::SEARCH_ERR;
        }
    }

    ros::Time time_2 = ros::Time::now();

    if ((time_2 - time_1).toSec() > 0.1)
        ROS_WARN("Time consume in A star path finding is %.3fs, iter=%d", (time_2 - time_1).toSec(), num_iter);

    return ASTAR_RET::SEARCH_ERR;
}

vector<Vector3d> AStar::getPath()
{
    vector<Vector3d> path;

    for (auto ptr : gridPath_)
        path.push_back(Index2Coord(ptr->index));

    reverse(path.begin(), path.end());
    return path;
}
vector<Vector3d> AStar::getPath_GLOBAL()
{
    vector<Vector3d> path;

    for (auto ptr : gridPath_)
        path.push_back(Index2Coord_GLOBAL(ptr->index));

    reverse(path.begin(), path.end());
    return path;
}
std::vector<Eigen::Vector3d> AStar::getVisitedNodes()
{
    std::vector<Eigen::Vector3d> visited_nodes;

    // 遍历所有栅格
    for (int i = 0; i < POOL_SIZE_[0]; i++)
    {
        for (int j = 0; j < POOL_SIZE_[1]; j++)
        {
            for (int k = 0; k < POOL_SIZE_[2]; k++)
            {
                GridNodePtr node = GridNodeMap_[i][j][k];
                // 筛选：当前轮次 + Close列表（搜索过的节点）
                if (node->rounds == search_rounds_ && node->state == GridNode::CLOSEDSET)
                {
                    // 用Index2Coord转换坐标，替代参考项目的node->coord
                    visited_nodes.push_back(Index2Coord_GLOBAL(node->index));
                }
            }
        }
    }
 cout << "A* 搜索节点数量: " << visited_nodes.size() << endl;
    return visited_nodes;
}
ASTAR_RET AStar::AstarSearch2D(const double step_size, Eigen::Vector3d start_pt, Eigen::Vector3d end_pt)
{
    // 2D固定Z轴
    fixed_z_ = start_pt.z(); 
      end_pt.z() = fixed_z_; 

    step_size_ = step_size;
    inv_step_size_ = 1.0 / step_size;

    Eigen::Vector3i start_idx, end_idx;
    if (!ConvertToIndexAndAdjustStartEndPoints_2D(start_pt, end_pt, start_idx, end_idx))
        return ASTAR_RET::INIT_ERR;

        ROS_INFO("start_idx:[%d,%d,%d] | end_idx:[%d,%d,%d]",
         start_idx.x(),start_idx.y(),start_idx.z(),
         end_idx.x(),end_idx.y(),end_idx.z());
        ROS_INFO("end_pt障碍物状态:%d",checkOccupancy(end_pt));
    end_idx.z() = start_idx.z();
    // 搜索轮次+1，无需重置全图
    search_rounds_ ++;

    // 重置OpenList
    openSet_ = std::priority_queue<GridNodePtr, std::vector<GridNodePtr>, NodeComparator>();
    GridNodePtr start_node = GridNodeMap_[start_idx[0]][start_idx[1]][start_idx[2]];
    GridNodePtr end_node   = GridNodeMap_[end_idx[0]][end_idx[1]][end_idx[2]];

    end_node->index = end_idx;
    end_node->rounds = search_rounds_; // 关键！标记为本轮搜索
    end_node->gScore = inf;            // 初始化代价
    end_node->fScore = inf;
    end_node->cameFrom = nullptr;
    end_node->state = GridNode::UNDEFINED;
    start_node->index = start_idx;
    // 初始化起点
    start_node->gScore = 0.0;
    start_node->fScore = getHeu_2D(start_node, end_node) * tie_breaker_;
    start_node->cameFrom = nullptr;
    start_node->rounds = search_rounds_;
    start_node->state = GridNode::OPENSET;
    openSet_.push(start_node);
   // cout << "A* 搜索节点数量: " << 1 << endl;
  ROS_INFO("start node_fscore=%.3f", start_node->fScore);
    GridNodePtr current_node = nullptr;
    Eigen::Vector3i current_idx;
    int max_iterations = POOL_SIZE_.x() * POOL_SIZE_.y() * 2;
    int iterations = 0;
    while (!openSet_.empty()&& iterations < max_iterations)
    {
         iterations++;
        current_node = openSet_.top();
        openSet_.pop();
        current_node->state = GridNode::CLOSEDSET;
        current_idx = current_node->index;
ROS_INFO("Search: %d | curr[%d,%d] | f=%.3f | target[%d,%d]",
         iterations, current_idx.x(), current_idx.y(), current_node->fScore,
         end_idx.x(), end_idx.y());

        if (current_idx == end_idx)
        {
         
            gridPath_ = retrievePath(current_node);
            ROS_INFO("curr:%d,%d,%d | target:%d,%d,%d",current_idx.x(),current_idx.y(),current_idx.z(),end_idx.x(),end_idx.y(),end_idx.z());
            return ASTAR_RET::SUCCESS;
        }

        // 2D 8方向遍历
        for (int dx = -1; dx <= 1; dx++)
        {
            for (int dy = -1; dy <= 1; dy++)
            {
                if (dx == 0 && dy == 0) continue;

                int nx = current_idx.x() + dx;
                int ny = current_idx.y() + dy;
                int nz = current_idx.z();

                // 边界检查
                if (nx < 0 || nx >= POOL_SIZE_.x() || 
                    ny < 0 || ny >= POOL_SIZE_.y() || 
                    nz < 0 || nz >= POOL_SIZE_.z())
                    {
                ROS_DEBUG("neigh[%d,%d]beyound pool", nx, ny);
                    continue;

                    }
                GridNodePtr neighbor = GridNodeMap_[nx][ny][nz];
                Eigen::Vector3d pt = Index2Coord_GLOBAL(Eigen::Vector3i(nx, ny, nz));
double cost = sqrt(dx*dx+dy*dy)*step_size_;
double new_g = current_node->gScore + cost;

                // 障碍物检查
                if (checkOccupancy(pt) == 1)
                    continue;

                // 初始化当前轮次节点
                if (neighbor->rounds != search_rounds_)
                {
                    neighbor->rounds = search_rounds_;
                    neighbor->gScore = inf;
                    neighbor->fScore = inf;
                    neighbor->cameFrom = nullptr;
                    neighbor->state = GridNode::UNDEFINED;
                     neighbor->index = Eigen::Vector3i(nx, ny, nz); 
                    ROS_DEBUG("initial neighbor[%d,%d]：rounds=%d", nx, ny, search_rounds_);
                }
                 // 打印邻居信息（此时gScore已是正确的INFINITY）
                ROS_INFO("[NEI]%d,%d | nr:%d sr:%d | g=%.3f new_g=%.3f | state:%d",
                         nx, ny, neighbor->rounds, search_rounds_, 
                         neighbor->gScore, new_g, (int)neighbor->state);
                // 跳过已关闭的节点
                if (neighbor->state == GridNode::CLOSEDSET)
                    continue;

                // 计算代价
               // double cost = sqrt(dx*dx + dy*dy) * step_size_;
                //double new_g = current_node->gScore + cost;

                // 更新节点
                if (new_g < neighbor->gScore)
                {
                    neighbor->gScore = new_g;
                    neighbor->fScore = new_g + getHeu_2D(neighbor, end_node) * tie_breaker_;
                    neighbor->cameFrom = current_node;

                    if (neighbor->state == GridNode::UNDEFINED)
                    {
                        neighbor->state = GridNode::OPENSET;
                        openSet_.push(neighbor);
                    }
                }
            }
        }
    }
    if (iterations >= max_iterations) {
        ROS_ERROR("%d", max_iterations);
    } else {
        ROS_ERROR(" | 起点[%d,%d] | 终点[%d,%d]",
                  start_idx.x(), start_idx.y(), end_idx.x(), end_idx.y());
    }
    return ASTAR_RET::SEARCH_ERR;
}