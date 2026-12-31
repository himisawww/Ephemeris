#pragma once
#include"htl/vector.h"
#include<mutex>
#include<condition_variable>
#include<deque>
#include<utility>
#include<chrono>

class ThreadPool{
public:
    // task function
    // the prototype of functions that will be executed(called/run) by worker threads of the pool
    typedef void (*TaskFunction)(void *task_paramter,size_t thread_index);
    // counter of subtasks
    // usage:
    //  declare a local variable TaskGroup group;
    //  call add_task/distribute_tasks/assign_task with &group to add tasks to this group,
    //  then wait_for_all(&group) will block until all the tasks of this group are done.
    // combined with get_thread_pool(), this mechanism can also be used in worker threads of a thread pool, recursively.
    class TaskGroup:private std::atomic_size_t{
        friend class ThreadPool;
    public:
        using std::atomic_size_t::load;
        TaskGroup():std::atomic_size_t(0){}
    };

    static constexpr size_t npos_tid=-1;
    static constexpr double minimum_wait_for=0.015625;
    static constexpr size_t maximum_default_concurrency=16;
private:
    static thread_local ThreadPool *this_thread_pool;
    static thread_local size_t this_thread_id;
    static thread_local size_t this_stack_depth;
    struct EmptyCallBack{};

    struct ThreadTask{
        TaskFunction task_function;
        void *parameter;
        TaskGroup *p_counter;
    };

    class TaskQueue{
        htl::vector<std::deque<ThreadTask>> v;
        size_t max_priority;
    public:
        TaskQueue();
        bool empty() const;
        size_t priority() const;
        void push(const ThreadTask &,size_t priority);
        ThreadTask pop();
    };

    htl::vector<std::thread> m_threads;
    TaskQueue m_tasks;
    std::deque<TaskQueue> m_thread_tasks;
    std::mutex m_mutex_distribute;
    std::mutex m_mutex_collect;
    std::condition_variable m_distribute;
    std::condition_variable m_collect;
    std::atomic_size_t m_size;
    std::atomic_size_t m_busy;
    
    static void thread_loop(ThreadPool *pPool,size_t thread_id,TaskGroup *p_group);

    // return depth in stack if current thread is in this pool, 0 otherwise
    inline size_t get_stack_depth();
    // return size() before call
    inline size_t resize_unchecked(size_t old_size,size_t n_threads);
    inline size_t expand_unchecked(size_t n_threads);

    ThreadPool(ThreadPool&&)=delete;
public:
    ThreadPool(size_t n_threads=maximum_default_concurrency);
    ~ThreadPool();

    //RAII wrapper of allocating a thread_local ThreadPool:
    //if a variable of this type is declared,
    // subsequent functions in the same thread can use get_thread_pool() to do tasks in parallel,
    // as long as the declared variable is in its life-time.
    //if current thread is a worker of a thread pool, declaring this is unnecessary (and effectless),
    //  as get_thread_pool() will return its parent thread pool.
    class LocalGuard{
        bool _alloc;
        LocalGuard(LocalGuard&&)=delete;
    public:
        LocalGuard(size_t n_threads=maximum_default_concurrency);
        ~LocalGuard();
    };

    //return either the pool created by LocalGuard, or the pool to which current thread is in;
    //nullptr if none.
    static ThreadPool *get_thread_pool(){ return this_thread_pool; }

    // task can be consumed by any thread
    // if size()<1, a resize(1) will occur
    void add_task(TaskFunction,void *param,TaskGroup *p_group=nullptr);

    // n tasks will be distributed to first n threads
    // if size()<n, a resize(n) will occur
    void distribute_tasks(size_t n,TaskFunction,void *param,TaskGroup *p_group=nullptr);

    // assign a task to a specific thread
    // assigned tasks have higher priority than those added by add_task()
    // if size()<thread_id+1, a resize(thread_id+1) will occur
    // must call run() after all assignments are done,
    //  if not, dead sleep can occur.
    void assign_task(size_t thread_id,TaskFunction,void *param,TaskGroup *p_group=nullptr);
    // wake up all threads to consume tasks
    // must call this after assign_task() calls
    void run();

    // number of worker threads
    size_t size();
    // return size() before call
    // internally calls wait_for_all() to ensure no resize while busy
    // shall not be called from a worker thread of this
    size_t resize(size_t n_threads);
    // return number of unfinished tasks
    size_t busy(){ return m_busy.load(); }

    // every wakeup_seconds, callback will be called if present
    template<typename Pred>
    void wait_for_all(TaskGroup *p_group,Pred &&callback,double wakeup_seconds=minimum_wait_for){
        const size_t thread_id=this==this_thread_pool?this_thread_id:npos_tid;
        if(thread_id!=npos_tid){
            HTL_RUNTIME_ASSERT(p_group);//dead wait: a task is waiting for all tasks of the same pool, including itself.
            ++this_stack_depth;
            thread_loop(this,thread_id,p_group);
            --this_stack_depth;
            return;//assert(!p_group.load());
        }

        std::unique_lock<std::mutex> lock(m_mutex_collect);
        while(p_group?p_group->load():m_busy.load()){
            if constexpr(std::is_same_v<Pred,EmptyCallBack>){
                m_collect.wait(lock);
            }
            else{
                m_collect.wait_for(lock,std::chrono::duration<double>((std::max)(minimum_wait_for,wakeup_seconds)));
                callback();
            }
        }
    }
    // block until all tasks are done
    // return true when success
    // return false if called from a worker thread of this without specifying a group (to avoid deadwait)
    void wait_for_all(TaskGroup *p_group=nullptr){ return wait_for_all(p_group,EmptyCallBack{}); }
};
