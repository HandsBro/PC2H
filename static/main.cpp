#include "Graph.h"
#include "Timer.h"
#include "Index.h"
#include <fstream>
#include <iostream>
#include <sstream>
#include <algorithm>
#include <map>
#include <vector>
#include <set>
#include <unordered_set>
#include <time.h>
#include <chrono>
#include <exception>

bool read_queries(const std::string& query_file,
    std::vector<std::pair<unsigned, unsigned> > *queries) {
  std::ifstream qf(query_file.c_str(), std::ios::in);
  if (!qf.is_open()) return false;
  std::string line;
  unsigned s, t;
  while (getline(qf, line)) {
    std::istringstream iss(line);
    if (iss >> s >> t) queries->push_back(std::make_pair(s, t));
  }
  return true;
}

int main(int argc, char *argv[]) {
  std::string graph_file = "", query_file = "", IndexFileStem = "";
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "-g") {         // graph file
      if (i + 1 == argc) return 1;
      graph_file = argv[++i];
    }
    else if (arg == "-q") {  // query file
      if (i + 1 == argc) return 1;
      query_file = argv[++i];
    }
    else if (arg == "-i") {  // query file
      if (i + 1 == argc) return 1;
      IndexFileStem = argv[++i];
      // op=true;
    }
  }

  std::cout << "graph file: " << graph_file << std::endl;
  std::cout << "query file: " << query_file << std::endl;
  Graph *g_;
  try {
    g_ = new Graph(graph_file);
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 1;
  }
  
  std::vector<std::pair<unsigned, unsigned> > queries;
  if (!read_queries(query_file, &queries)) {
    std::cerr << "Cannot open query file: " << query_file << '\n';
    delete g_;
    return 1;
  }
  for (const auto& query : queries) {
    if (query.first >= g_->num_nodes() || query.second >= g_->num_nodes()) {
      std::cerr << "Query node ID out of range\n";
      delete g_;
      return 1;
    }
  }

  unsigned rt = g_->num_nodes()-1;
  Index id(g_,rt);
  try {
    id.PI2();
    id.PI();
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    delete g_;
    return 1;
  }
  std::cout << "Init over ... " << std::endl;
  id.in_score();
  id.out_score();
  auto start = std::chrono::high_resolution_clock::now();
  id.calculate_order();
  id._2hop();
  auto stop = std::chrono::high_resolution_clock::now();
  double constructiontime = std::chrono::duration<double,std::milli>(stop-start).count();
  std::cout<<"Indexing done\n";

  auto start2 = std::chrono::high_resolution_clock::now();
  id.compression();
  id.compress_edges();
  auto stop2 = std::chrono::high_resolution_clock::now();
  double compress_time = std::chrono::duration<double,std::milli>(stop2-start2).count();

  id.query(&queries);
  id.reachtest();
  id.storage();//storage information

  id.test_dynamic_updates();//affects query

  std::cout << "Construction: (" << constructiontime << " ms)" << std::endl;
  std::cout << "Compressed time: (" << compress_time << " ms)" << std::endl;
  
  delete g_;
  std::cout << "Done.\n";
  return 0;
  
}
