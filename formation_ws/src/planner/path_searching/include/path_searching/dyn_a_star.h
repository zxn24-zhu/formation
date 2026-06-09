#ifndef _DYN_A_STAR_H_
#define _DYN_A_STAR_H_

#include <iostream>
#include <ros/ros.h>
#include <ros/console.h>
#include <Eigen/Eigen>
#include <plan_env/grid_map.h>
#include <queue>

constexpr double inf = 1e20;
struct GridNode;
typedef GridNode *GridNodePtr;

enum ASTAR_RET
{
	SUCCESS,
	INIT_ERR,
	SEARCH_ERR
};

struct GridNode
{
	enum enum_state
	{
		OPENSET = 1,
		CLOSEDSET = 2,
		UNDEFINED = 3
	};

	int rounds{0}; // Distinguish every call
	enum enum_state state
	{
		UNDEFINED
	};
	Eigen::Vector3i index;
    double gScore{inf}, fScore{inf};
	GridNodePtr cameFrom{NULL};
};

class NodeComparator
{
public:
	bool operator()(GridNodePtr node1, GridNodePtr node2)
	{
		return node1->fScore > node2->fScore;
	}
};

class AStar
{
private:
	GridMap::Ptr grid_map_;
     int search_rounds_{0};
	inline void coord2gridIndexFast(const double x, const double y, const double z, int &id_x, int &id_y, int &id_z);
    bool use_large_inflation_ = true;
	double getDiagHeu(GridNodePtr node1, GridNodePtr node2);
	double getManhHeu(GridNodePtr node1, GridNodePtr node2);
    inline double getHeu_2D(GridNodePtr node1, GridNodePtr node2);
	double getDiagHeu_2D(GridNodePtr node1, GridNodePtr node2);
	double getEuclHeu(GridNodePtr node1, GridNodePtr node2);
	inline double getHeu(GridNodePtr node1, GridNodePtr node2);

	bool ConvertToIndexAndAdjustStartEndPoints(const Eigen::Vector3d start_pt, const Eigen::Vector3d end_pt, Eigen::Vector3i &start_idx, Eigen::Vector3i &end_idx);
    bool ConvertToIndexAndAdjustStartEndPoints_2D(const Eigen::Vector3d start_pt, const Eigen::Vector3d end_pt, Eigen::Vector3i &start_idx, Eigen::Vector3i &end_idx);
	inline Eigen::Vector3d Index2Coord(const Eigen::Vector3i &index) const;
	inline bool Coord2Index(const Eigen::Vector3d &pt, Eigen::Vector3i &idx) const;
	inline bool Coord2Index_GLOBAL(const Eigen::Vector3d &pt, Eigen::Vector3i &idx) const;
    inline Eigen::Vector3d Index2Coord_GLOBAL(const Eigen::Vector3i &index) const;
	//bool (*checkOccupancyPtr)( const Eigen::Vector3d &pos );

	inline int checkOccupancy(const Eigen::Vector3d &pos) 
	{ 
		    if (use_large_inflation_)
        return grid_map_->getInflateOccupancyLarge(pos);
    else
        return grid_map_->getInflateOccupancy(pos);
	
	}

	std::vector<GridNodePtr> retrievePath(GridNodePtr current);

	double step_size_, inv_step_size_;
	double fixed_z_=0; // 专门存储2D搜索的固定Z值
	Eigen::Vector3d center_;
	Eigen::Vector3i CENTER_IDX_, POOL_SIZE_;
	const double tie_breaker_ = 1.0 + 1.0 / 10000;

	std::vector<GridNodePtr> gridPath_;

	GridNodePtr ***GridNodeMap_;
	std::priority_queue<GridNodePtr, std::vector<GridNodePtr>, NodeComparator> openSet_;

	int rounds_{0};

public:
	typedef std::shared_ptr<AStar> Ptr;

	AStar(){};
	~AStar();

	void initGridMap(GridMap::Ptr occ_map, const Eigen::Vector3i pool_size);
     ASTAR_RET AstarSearch2D(const double step_size, Eigen::Vector3d start_pt, Eigen::Vector3d end_pt);
	ASTAR_RET AstarSearch(const double step_size, Eigen::Vector3d start_pt, Eigen::Vector3d end_pt);
    void setUseLargeInflation(bool use) { use_large_inflation_ = use; }
	 std::vector<Eigen::Vector3d> getVisitedNodes(); 
	std::vector<Eigen::Vector3d> getPath();
	std::vector<Eigen::Vector3d> getPath_GLOBAL();
};

inline double AStar::getHeu(GridNodePtr node1, GridNodePtr node2)
{
	return tie_breaker_ * getDiagHeu(node1, node2);
}
inline double AStar::getHeu_2D(GridNodePtr node1, GridNodePtr node2)
{
	return  getDiagHeu_2D(node1, node2);
}
//void globalsetCenter(const Eigen::Vector3d& center) { center_ = center; }
inline Eigen::Vector3d AStar::Index2Coord(const Eigen::Vector3i &index) const
{
	return ((index - CENTER_IDX_).cast<double>() * step_size_) + center_;
};
inline Eigen::Vector3d AStar::Index2Coord_GLOBAL(const Eigen::Vector3i &index) const
{
 Eigen::Vector3d world_pt = grid_map_->getOrigin();
    world_pt.x() += index.x() * step_size_;
    world_pt.y() += index.y() * step_size_;
    world_pt.z() = fixed_z_;   // 始终返回固定高度
    return world_pt;
    // Eigen::Vector3d local_pt = index.cast<double>() * step_size_;
    // Eigen::Vector3d world_pt = local_pt + grid_map_->getOrigin();
    // world_pt.z() = fixed_z_; 

    // return world_pt;
};
inline bool AStar::Coord2Index(const Eigen::Vector3d &pt, Eigen::Vector3i &idx) const
{
	idx = ((pt - center_) * inv_step_size_ + Eigen::Vector3d(0.5, 0.5, 0.5)).cast<int>() + CENTER_IDX_;

	if (idx(0) < 0 || idx(0) >= POOL_SIZE_(0) || idx(1) < 0 || idx(1) >= POOL_SIZE_(1) || idx(2) < 0 || idx(2) >= POOL_SIZE_(2))
	{
		ROS_ERROR("Ran out of pool, index=%d %d %d", idx(0), idx(1), idx(2));
		return false;
	}

	return true;
};
inline bool AStar::Coord2Index_GLOBAL(const Eigen::Vector3d &pt, Eigen::Vector3i &idx) const
{
	    Eigen::Vector3d local_pt;
    local_pt.x() = pt.x() - grid_map_->getOrigin().x();
    local_pt.y() = pt.y() - grid_map_->getOrigin().y();
    local_pt.z() = pt.z(); // Z轴直接赋值，不做任何偏移！
      local_pt.z() = 0.0;  // 2D 搜索，z 全映射到第 0 层
    
    idx = (local_pt * inv_step_size_ + Eigen::Vector3d(0.5, 0.5, 0.5)).cast<int>();
    idx.z() = 0;         // 强制为 0
    // 边界检查
    if (idx(0) < 0 || idx(0) >= POOL_SIZE_(0) || 
        idx(1) < 0 || idx(1) >= POOL_SIZE_(1) || 
        idx(2) < 0 || idx(2) >= POOL_SIZE_(2))
    {
        ROS_ERROR("Ran out of pool, pt=(%.2f,%.2f,%.2f) idx=(%d,%d,%d)", 
                  pt.x(), pt.y(), pt.z(), idx.x(), idx.y(), idx.z());
        return false;
    }
    return true;
}

#endif
