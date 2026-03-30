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

void read_queries(const std::string& query_file,
    std::vector<std::pair<unsigned, unsigned> > *queries) {
  std::ifstream qf(query_file.c_str(), std::ios::in);
  if (qf.is_open()) {
    std::string line;
    unsigned s, t;
    if (!qf.eof()) {
      while (qf.good()) {
        getline(qf, line);
        if (line.length()) {
          std::istringstream iss(line, std::istringstream::in);
          iss >> s;
          iss >> t;
          queries->push_back(std::make_pair(s, t));
        }
      }
    }
  }
}

int main(int argc, char *argv[]) {
  std::string graph_file = "", query_file = "", IndexFileStem = "";
  for (int i = 0; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "-g") {         // graph file
      graph_file = argv[++i];
    }
    else if (arg == "-q") {  // query file
      query_file = argv[++i];
    }
    else if (arg == "-i") {  // query file
      IndexFileStem = argv[++i];
      // op=true;
    }
  }

  std::cout << "graph file: " << graph_file << std::endl;
  std::cout << "query file: " << query_file << std::endl;
  Graph *g_ = new Graph(graph_file);
  
  std::vector<std::pair<unsigned, unsigned> > queries;
  read_queries(query_file, &queries);

  unsigned rt = g_->num_nodes()-1;
  Index id(g_,rt);
  id.PI2();
  id.PI();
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