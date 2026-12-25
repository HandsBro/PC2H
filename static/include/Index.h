#ifndef INDEX_H_
#define INDEX_H_
//--------------------------------------------------------------------------------------------------
#include "Graph.h"
#include "Timer.h"
//--------------------------------------------------------------------------------------------------
#include <map>
#include <vector>
#include <set>
#include <unordered_set>
#include <unordered_map>
#include <algorithm>
#include <queue>
#include <string.h>
//--------------------------------------------------------------------------------------------------
#define NUM_THREADS 2 //for BFS only.
//--------------------------------------------------------------------------------------------------
struct queue_unit{
	int node;
	double score;
  int sum;
  queue_unit(int a, double sdg, int sm) : node(a), score(sdg), sum(sm) {}
	bool operator<(const queue_unit& a) const{
    if (score == a.score) return sum < a.sum;
		else if(score > 0 && a.score>0) return score < a.score;
    else if(score > 0 && a.score==0) return false;
    else if(score == 0 && a.score>0) return true; 
    return false;
	}
};

struct VectorPairHash {
    std::size_t operator()(const std::pair<std::vector<unsigned>, std::vector<unsigned>>& pair) const {
        std::size_t seed = 0;
        for (const auto& v : pair.first) {
            seed ^= std::hash<int>{}(v) + 0x9e3779b9 + (seed<<6) + (seed>>2);
        }
        for (const auto& v : pair.second) {
            seed ^= std::hash<int>{}(v) + 0x9e3779b9 + (seed<<6) + (seed>>2);
        }
        return seed;
    }
};

struct VectorPairEqual {
    bool operator()(const std::pair<std::vector<unsigned>, std::vector<unsigned>>& lhs, const std::pair<std::vector<unsigned>, std::vector<unsigned>>& rhs) const {
        return lhs.first == rhs.first && lhs.second == rhs.second;
    }
};

class Index {
private:
  Graph *g;
  unsigned root;
  unsigned n_;
  unsigned Ctr;
  int labelsize;
  int labelsize_c;
  int max_level;
  int reachable;
  double debug_time = 0.0;
  double debug_time2 = 0.0;
  bool puredegree;
  int testsize;

  std::vector<unsigned> level;
  std::vector<unsigned> level2;
  std::vector<unsigned> level_c;
  std::vector<unsigned> level2_c;
  std::vector<std::vector<unsigned> > levelNodes; //classify nodes based on the levels.
  std::vector<double> inscores;
  std::vector<double> outscores;
  std::vector<unsigned> calculated_order;
  std::priority_queue<queue_unit> pq_node_score;
  std::priority_queue<queue_unit> pq_node_score_leaves;
  std::priority_queue<queue_unit> pq_node_score_heavy;
  std::vector<std::vector<unsigned> > IN;
  std::vector<std::vector<unsigned> > OUT; 
  std::vector<std::vector<unsigned> > CIN;
  std::vector<std::vector<unsigned> > COUT;
  std::vector<unsigned> c_roots; 
  std::vector<int> visited;
  std::vector<int> redundant;
  std::vector<unsigned> * in_degree; 
  std::vector<unsigned> masked;
  std::vector<unsigned> maskedindex;
  std::unordered_map<std::pair<std::vector<unsigned>, std::vector<unsigned>>, std::unordered_set<unsigned>, VectorPairHash, VectorPairEqual> vectorGroups;
  std::unordered_map<unsigned, std::unordered_set<unsigned>> ref_clusters;
  std::pair<std::vector<unsigned>, std::vector<unsigned>> vectors;//key
  std::vector<std::vector<unsigned> > cpd;
  std::vector<std::vector<unsigned> > cnb;
  std::vector<std::vector<unsigned> > cnb2;
  std::vector<unsigned> reduction_ref;
  std::vector<unsigned> origianl_ref;
  std::vector<unsigned> cin_degree;
  std::vector<unsigned> cout_degree;
  std::vector<unsigned> delete_order;
  std::vector<unsigned> queriesbuildin;
  std::queue<unsigned> ranks;

  using CompSig = std::pair<std::vector<unsigned>, std::vector<unsigned>>;
  std::map<CompSig, std::set<unsigned>> signature_map;
  std::unordered_map<unsigned, CompSig> signature_keys;
  void erase_signature(unsigned cid);
  void add_signature(unsigned cid);


public:
  /// constructor
  Index(Graph *g, unsigned rt);

  /// destructor
  ~Index();

  ///public
  unsigned PI();
  unsigned PI2();
  void out_score();
  void in_score();
  void calculate_order();
  void calculate_order_c();
  unsigned levelFilter(unsigned node);
  unsigned levelFilter_root(unsigned node);
  void _2hop();
  void _2hop_c();
  void output(std::string indexfile);
  void express();
  void storage();
  bool reachability(unsigned & u, unsigned & v);
  bool reachability_c(unsigned *u, unsigned *v);
  double get_debugtime();
  void clear_dummy();
  bool mergeCheck(unsigned *u, unsigned *v);
  bool mergeCheck_log(unsigned & u, unsigned & v);
  bool mergeCheck_c(unsigned *u, unsigned *v);
  void outputGraph();
  void outputQuery(std::vector<std::pair<unsigned, unsigned> > * Queries);
  void masknodes(int masksize);
  void nodes_delete();
  int compression();
  void compress_edges();
  int insert_node(unsigned u, const std::vector<unsigned>& orig_nb, const std::vector<unsigned>& orig_pd);
  int delete_node(unsigned u);
  void test_dynamic_updates();
  void update_mapping();
  void vector_delete(std::vector<unsigned> * vec, unsigned target);
  size_t hashvalue(std::pair<std::vector<unsigned>, std::vector<unsigned>> pair);
  void query(std::vector<std::pair<unsigned, unsigned> > *queries);
  void reachtest();
  void BFS(unsigned node);
  void BFStest();
  inline Graph* get_graph() const {
    return g;
  }

  template<class ForwardIterator>
  inline size_t argmin(ForwardIterator first, ForwardIterator last)
  {
      return std::distance(first, std::min_element(first, last));
  }

  template<class ForwardIterator>
  inline size_t argmax(ForwardIterator first, ForwardIterator last)
  {
      return std::distance(first, std::max_element(first, last));
  }
};
//--------------------------------------------------------------------------------------------------
#endif /* INDEX_H_ */
