// A minimal TCP transport for bench_net: length-prefixed frames over one stream socket, so the
// sender and the receiver can run in separate processes (on one host, behind tc netem, or on two
// hosts). Only the benchmark uses it; the protocol code itself exchanges byte strings.
#pragma once
#include <arpa/inet.h>
#include <cerrno>
#include <cstring>
#include <netdb.h>
#include <netinet/in.h>
#include <netinet/tcp.h>
#include <stdexcept>
#include <string>
#include <sys/socket.h>
#include <sys/uio.h>
#include <unistd.h>
#include <vector>
#include "util.h"

namespace ari {
struct Conn {
  int fd = -1;
  size_t sent = 0, recvd = 0;  // payload bytes (frame headers not counted)
  ~Conn() { if (fd >= 0) ::close(fd); }
  static void tune(int fd) {
    int one = 1; setsockopt(fd, IPPROTO_TCP, TCP_NODELAY, &one, sizeof one);
    int big = 64 << 20;  // request large buffers; the kernel caps them at net.core.{w,r}mem_max
    setsockopt(fd, SOL_SOCKET, SO_SNDBUF, &big, sizeof big);
    setsockopt(fd, SOL_SOCKET, SO_RCVBUF, &big, sizeof big);
  }
  void write_all(const uint8_t* p, size_t n) {
    while (n) {
      ssize_t k = ::send(fd, p, n, MSG_NOSIGNAL);
      if (k < 0) { if (errno == EINTR) continue; throw std::runtime_error(std::string("send: ") + strerror(errno)); }
      p += k; n -= (size_t)k;
    }
  }
  void read_all(uint8_t* p, size_t n) {
    while (n) {
      ssize_t k = ::recv(fd, p, n, 0);
      if (k == 0) throw std::runtime_error("connection closed by the other party");
      if (k < 0) { if (errno == EINTR) continue; throw std::runtime_error(std::string("recv: ") + strerror(errno)); }
      p += k; n -= (size_t)k;
    }
  }
  // one flight: several messages written back to back, each with a 4-byte length
  void send_flight(const std::vector<const Bytes*>& msgs) {
    Bytes buf;
    size_t tot = 0; for (auto m : msgs) tot += 4 + m->size();
    buf.reserve(tot);
    for (auto m : msgs) {
      uint32_t L = (uint32_t)m->size();
      for (int i = 0; i < 4; i++) buf.push_back((uint8_t)(L >> (8 * i)));
      buf.insert(buf.end(), m->begin(), m->end());
      sent += m->size();
    }
    write_all(buf.data(), buf.size());
  }
  Bytes recv_msg() {
    uint8_t h[4]; read_all(h, 4);
    uint32_t L = (uint32_t)h[0] | ((uint32_t)h[1] << 8) | ((uint32_t)h[2] << 16) | ((uint32_t)h[3] << 24);
    Bytes b(L); if (L) read_all(b.data(), L);
    recvd += L;
    return b;
  }
  // small control values (start signal, timestamps, statistics), not counted as payload
  void send_ctl(const void* p, size_t n) { write_all((const uint8_t*)p, n); }
  void recv_ctl(void* p, size_t n) { read_all((uint8_t*)p, n); }
};

// listen on host:port (port 0: an ephemeral port, returned in *bound)
inline int tcp_listen(const std::string& host, int port, int* bound) {
  int s = ::socket(AF_INET, SOCK_STREAM, 0);
  if (s < 0) throw std::runtime_error("socket");
  int one = 1; setsockopt(s, SOL_SOCKET, SO_REUSEADDR, &one, sizeof one);
  Conn::tune(s);  // buffer sizes are inherited by accepted sockets
  sockaddr_in a; memset(&a, 0, sizeof a); a.sin_family = AF_INET; a.sin_port = htons((uint16_t)port);
  if (inet_pton(AF_INET, host.c_str(), &a.sin_addr) != 1) a.sin_addr.s_addr = htonl(INADDR_ANY);
  if (::bind(s, (sockaddr*)&a, sizeof a) < 0) throw std::runtime_error(std::string("bind: ") + strerror(errno));
  if (::listen(s, 1) < 0) throw std::runtime_error("listen");
  socklen_t len = sizeof a; getsockname(s, (sockaddr*)&a, &len);
  if (bound) *bound = ntohs(a.sin_port);
  return s;
}
inline void tcp_accept(int ls, Conn& c) {
  c.fd = ::accept(ls, nullptr, nullptr);
  if (c.fd < 0) throw std::runtime_error("accept");
  Conn::tune(c.fd);
}
inline void tcp_connect(const std::string& host, int port, Conn& c, int tries = 200) {
  addrinfo hints; memset(&hints, 0, sizeof hints); hints.ai_family = AF_INET; hints.ai_socktype = SOCK_STREAM;
  addrinfo* res = nullptr;
  if (getaddrinfo(host.c_str(), std::to_string(port).c_str(), &hints, &res) != 0 || !res) throw std::runtime_error("cannot resolve " + host);
  for (int t = 0; t < tries; t++) {
    int s = ::socket(AF_INET, SOCK_STREAM, 0);
    Conn::tune(s);
    if (::connect(s, res->ai_addr, res->ai_addrlen) == 0) { c.fd = s; freeaddrinfo(res); return; }
    ::close(s); usleep(50000);
  }
  freeaddrinfo(res);
  throw std::runtime_error("cannot connect to " + host + ":" + std::to_string(port));
}
inline double mono_now() { timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + ts.tv_nsec * 1e-9; }
}  // namespace ari
