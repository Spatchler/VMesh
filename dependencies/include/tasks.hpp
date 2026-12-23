#pragma once

#include "colours.hpp"

#include <print>
#include <chrono>
#include <cmath>
#include <iostream>
#include <memory>
#include <thread>
#include <mutex>
#include <string>

using namespace Colours;

/* ○
 * →
 * ✓
 * ━─
 */

namespace Tasks {
  class Timer {
  public:
    Timer() {
      start();
    }
  
    std::chrono::duration<double> getTime() const {
      return std::chrono::system_clock::now() - mStartTime;
    }

    void start() {
      mStartTime = std::chrono::system_clock::now();
    }
  protected:
    std::chrono::time_point<std::chrono::system_clock> mStartTime;
  };

  class ScopedTimer: public Timer {
  public:
    ScopedTimer(std::string&& pName) {
      mName = std::move(pName);
      start();
      std::println("'{0}' timer started", mName);
    }
  
    ~ScopedTimer() {
      std::println("'{0}' timer stopped: {1}", mName, getTime());
    }
  protected:
    std::string mName;
  };

  class Task {
  public:
    Task() = default;
    Task(std::string&& pName)
    :mName(std::move(pName)) {
    }

    void setLineWidth(uint pLineWidth) {
      std::lock_guard<std::mutex> lock(mSubTasksMutex);
      mLineWidth = pLineWidth;
      for (auto& s: mSubTasks)
        s->setLineWidth(mLineWidth - 4);
    }

    uint getLineWidth() {
      return mLineWidth;
    }

    void lockSubTasks() {
      mSubTasksMutex.lock();
      for (auto& i: mSubTasks)
        i->lockSubTasks();
    }

    void unlockSubTasks() {
      mSubTasksMutex.unlock();
      for (auto& i: mSubTasks)
        i->unlockSubTasks();
    }

    void addSubTask(const std::shared_ptr<Task>& pTask) {
      pTask->attach(mDepth + 1);
      std::scoped_lock lock(mSubTasksMutex);
      mSubTasks.emplace_back(pTask);
      pTask->setLineWidth(mLineWidth - 4);
    }

    void attach(uint pDepth) {
      std::scoped_lock lock(mAttachMtx);
      if (mAttached) throw std::runtime_error("Cannot attache an already attached task");
      mDepth = pDepth;
      mAttached = true;
    }

    void detach() {
      std::scoped_lock lock(mAttachMtx);
      mAttached = false;
    }

    uint getNumLines() {
      uint numLines = 1;
      for (auto& s: mSubTasks)
        numLines += s->getNumLines();
      return numLines;
    }

    void begin() {
      mIsStarted = true;
      mTimer.start();
    }

    void tick() {
      if (mIsComplete) mText = mCompletedText;
      else if (!mIsStarted) {
        mText = "○ " + mName;
        for (uint i = mText.size(); i < mLineWidth; ++i)
          mText += " ";
      }
      else tickImpl();
      mAllText = mText;
      for (int i {0}; i < mSubTasks.size(); ++i) {
        mSubTasks[i]->tick();
        mAllText += fgB::black;
        mAllText += "\n  │ ";
        for (uint j {0u}; j < mDepth; ++j) mAllText += "  │ ";
        mAllText += fg::reset;
        mAllText += mSubTasks[i]->getText();
      }
    }

    std::chrono::duration<double> getTime() const {
      if (!mIsStarted) return std::chrono::seconds(0);
      if (mIsComplete) return mCompletedTime;
      return mTimer.getTime();
    }

    const std::string& getText() const { return mAllText; }

    bool isComplete() const { return mIsComplete; }

    void setName(const std::string& pName) { mName = pName; }
    void setName(std::string&& pName) { mName = std::move(pName); }

    const std::string& getName() const { return mName; }

    void complete(bool pSuccess) {
      mCompletedTime = mTimer.getTime();
      mCompletedText =
        pSuccess
        ? std::format("{}✓{} {}", fg::green, fg::reset, getCompletedText(pSuccess))
        : std::format("{}✖{} {}", fg::red, fg::reset, getCompletedText(pSuccess));
      std::string time = std::format("{}", getTime());
      // the -2 here is for the two escape characters
      for (uint i = mCompletedText.size() - 2; i < (mLineWidth - time.size()); ++i)
        mCompletedText += " ";
      mCompletedText += time;
      mIsComplete = true;
    }

    void reset() {
      mIsComplete = false;
      mIsStarted = false;
    }

    static void globalTick() {
      mDots = mStates[++mStateIndex/8 % mStates.size()];
    }
  protected:
    virtual std::string getCompletedText(bool pSuccess) {
      return mName;
    }

    virtual void tickImpl() {
      mText = std::format("{}→{} {}{}", fg::magenta, fg::reset, mName, mDots);
    }
    std::string mName;
    std::string mText;
    std::vector<std::shared_ptr<Task>> mSubTasks;
    uint mLineWidth {100};

    static const std::string& getDots() {
      return mDots;
    }
  private:
    inline static std::string mDots;
    inline static uint8_t mStateIndex {0};
    inline static const std::vector<std::string> mStates {"   ", ".  ", ".. ", "..."};
    std::mutex mSubTasksMutex, mAttachMtx;
    std::string mCompletedText, mAllText;
    std::chrono::duration<double> mCompletedTime;
    std::atomic<bool> mIsComplete {false}, mIsStarted {false};
    bool mAttached {false};
    uint mDepth {};
    Timer mTimer;
  };

  class SpinnerTask: public Task {
  public:
    SpinnerTask(std::string&& pName)
    :Task(std::move(pName)) {
    }

    void setSpinnerStates(std::vector<std::string>&& pSpinnerStates) {
      mSpinnerStates = std::move(pSpinnerStates);
    }
  protected:
    void tickImpl() override {
      mText = std::format("{}{}{} {}{}", fg::magenta, mSpinnerStates[++mSpinnerStateIndex % mSpinnerStates.size()], fg::reset, mName, getDots());
    }

    uint8_t mSpinnerStateIndex {0};
    inline static std::vector<std::string> mSpinnerStates {"⠋", "⠙", "⠹", "⠸", "⠼", "⠴", "⠦", "⠧", "⠇", "⠏"};
  };

  class ProgressBarTask: public SpinnerTask {
  public:
    ProgressBarTask(std::string&& pName, std::atomic<uint64_t>* pCounter, uint64_t pTotal, uint pBarWidth, uint pPercentExponent)
    :SpinnerTask(std::move(pName)),
    mCounter(pCounter),
    mTotal(pTotal),
    mTotalInv(pTotal == 0 ? 0 : 1./pTotal),
    mBarWidth(pBarWidth),
    mPercentExponent(pPercentExponent)
    {}

    void setCounter(std::atomic<uint64_t>* pCounter) {
      mCounter = pCounter;
    }

    void setTotal(uint64_t pTotal) {
      mTotal = pTotal;
      mTotalInv = pTotal == 0 ? 0 : 1./pTotal;
    }
  protected:
    std::string getCompletedText(bool pSuccess) override {
      // std::string text = std::format("{} 100% {} {} / {}", mName, getBar(mBarWidth, mBarWidth), mTotal, mTotal);
      return std::format("{} 100% {} / {}", mName, mTotal, mTotal);
    }

    void tickImpl() override {
      double percent {mCounter == nullptr ? 0 : mCounter->load() * mTotalInv};
      percent = std::pow(percent, mPercentExponent);
      int ipercent {static_cast<int>(percent*100)};
      double barPercent = percent * mBarWidth;
      // double barPercent {mCounter == nullptr ? 0 : mCounter->load() * mBarMultiplier};
      int iBarPercent {static_cast<int>(barPercent)};
      mText = std::format("{}{}{} {} {}% {} {} / {}", fg::magenta, mSpinnerStates[++mSpinnerStateIndex % mSpinnerStates.size()], fg::reset, mName, ipercent, getBar(iBarPercent, barPercent), mCounter->load(), mTotal);
    }

    std::string getBar(int pIPercent, double pDPercent) {
      double diff {pDPercent - static_cast<double>(pIPercent)};
      // std::array<std::string, 4> partial {"░","▒","▓","█"};
      std::array<std::string, 2> partial {"─", "━"};
      // std::array<std::string, 7> partial {"⣀","⣄","⣤","⣦","⣶","⣷","⣿"};
      std::string bar {""};
      bar += fg::magenta;
      for (uint i = 0; i <= pIPercent; ++i)
        bar += partial.back();
        // bar += "━";
        // bar += "█";
        // bar += "￭";
      if (pIPercent != mBarWidth) bar += partial.at(std::min((double)partial.size() - 1, std::ceil(diff * partial.size())));
      bar += fgB::black;
      for (uint i = pIPercent; i < mBarWidth - 1; ++i)
        bar += partial.at(0);
        // bar += "━";
        // bar += "░";
        // bar += "・";
      bar += fg::reset;
      return bar;
    }

    std::atomic<uint64_t>* mCounter;
    uint64_t mTotal;
    double mTotalInv;
    uint mBarWidth;
    uint mPercentExponent;
  };

  class TaskList {
  public:
    TaskList() = default;
    TaskList(uint pLineWidth) : mLineWidth(pLineWidth) {}
    TaskList(const std::vector<std::shared_ptr<Task>>& pTasks, uint pLineWidth = 100)
    :mTasks(pTasks), mLineWidth(pLineWidth) {
    }
    TaskList(std::vector<std::shared_ptr<Task>>&& pTasks, uint pLineWidth = 100)
    :mTasks(std::move(pTasks)), mLineWidth(pLineWidth) {
    }

    void addTask(const std::shared_ptr<Task>& pTask) {
      pTask->attach(0);
      std::lock_guard<std::mutex> lock(mTasksMutex);
      mTasks.emplace_back(pTask);
      pTask->setLineWidth(mLineWidth);
    }

    void setUpdateFrequency_ms(uint pF) {
      mUpdateFrequency_ms = pF;
    }

    void begin(bool pShouldMoveCursor = true) {
      auto job = [this](bool pShouldMoveCursor) {
        for (; !this->mIsComplete.load();) {
          std::this_thread::sleep_for(std::chrono::milliseconds(this->mUpdateFrequency_ms.load()));
          this->tickPrint(pShouldMoveCursor);
        }
      };
      mLogThread = new std::thread(job, pShouldMoveCursor);
    }

    void tickPrint(bool pShouldMoveCursor = true) {
      std::lock_guard<std::mutex> lock1(mTasksMutex);
      if (mTasks.size() == 0) return;
      if (pShouldMoveCursor) moveCursorUp(mPreviousNumLines);
      mPreviousNumLines = 1;
      Task::globalTick();
      for (uint i = 0; i < mTasks.size(); ++i) {
        auto& j {mTasks[i]};
        j->lockSubTasks();
        j->tick();
        std::lock_guard<std::mutex> lock2(mLogMutex);
        std::println("{}", j->getText());
        mPreviousNumLines += j->getNumLines();
        j->unlockSubTasks();
      }
    }

    void lockLogMutex() {
      mLogMutex.lock();
    }

    void unlockLogMutex() {
      mLogMutex.unlock();
    }

    void markComplete() {
      mIsComplete.store(true);
    }

    bool isComplete() {
      if (mLogThread == nullptr) return true;
      return mLogThread->joinable();
    }

    void wait() {
      if (mLogThread == nullptr) return;
      mLogThread->join();
      delete mLogThread;
      mLogThread = nullptr;
    }

    void stop() {
      markComplete();
      wait();
    }
  private:
    static inline void moveCursorUp(uint lines) { std::println("\033[{}A", lines); }

    uint mLineWidth {100};
    std::vector<std::shared_ptr<Task>> mTasks;
    std::mutex mTasksMutex;
    uint mPreviousNumLines {0};
    std::thread* mLogThread {nullptr};
    std::atomic<bool> mIsComplete {false};
    std::atomic<uint> mUpdateFrequency_ms {60};
    bool mFirstPrint {true};
    std::mutex mLogMutex;
  };
}
