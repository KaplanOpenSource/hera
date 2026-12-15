import { describe, it, expect, afterEach, beforeEach } from 'vitest';
import { render, screen, cleanup, fireEvent } from '@testing-library/react';
import { AppletRunLog } from '../src/components/applet/AppletRunLog';
import { useWorkflowRunStore, WorkflowRunStatus } from '../src/stores/useWorkflowRunStore';

const setRun = (status: WorkflowRunStatus, error: string, chunks: { name: string, text: string }[]) => {
  useWorkflowRunStore.setState({ runs: { w: { token: 't', status, error, chunks } } });
};

beforeEach(() => {
  useWorkflowRunStore.setState({ runs: {}, oldRuns: {} });
});

afterEach(() => {
  cleanup();
});

describe('AppletRunLog', () => {
  it('shows a neutral line when there is no run yet', () => {
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('No run yet.')).toBeTruthy();
  });

  it('ignores a run of another workflow', () => {
    setRun(WorkflowRunStatus.Done, '', [{ name: '__between__', text: 'other workflow line' }]);
    render(<AppletRunLog workflowName="other" />);

    expect(screen.getByText('No run yet.')).toBeTruthy();
    expect(screen.queryByText('other workflow line')).toBeNull();
  });

  it('shows the chunks of a running run with a running hint', () => {
    setRun(WorkflowRunStatus.Running, '', [{ name: 'SayHello_0', text: 'partial line while running' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('Running…')).toBeTruthy();
    expect(screen.getByText('partial line while running')).toBeTruthy();
  });

  it('shows the chunks of a finished run', () => {
    setRun(WorkflowRunStatus.Done, '', [{ name: 'SayHello_0', text: 'final output line' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.queryByText('Running…')).toBeNull();
    expect(screen.getByText('final output line')).toBeTruthy();
  });

  it('shows the error of a failed run', () => {
    setRun(WorkflowRunStatus.Error, 'it broke', [{ name: 'SayHello_0', text: 'log that led to the failure' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('it broke')).toBeTruthy();
    expect(screen.getByText('log that led to the failure')).toBeTruthy();
  });

  it('renders no past-runs list', () => {
    render(<AppletRunLog workflowName="w" />);
    expect(screen.queryByRole('button', { name: 'Past runs' })).toBeNull();
    expect(screen.queryByTestId('past-runs-badge')).toBeNull();
    cleanup();

    setRun(WorkflowRunStatus.Done, '', [{ name: 'SayHello_0', text: 'final output line' }]);
    render(<AppletRunLog workflowName="w" />);
    expect(screen.queryByRole('button', { name: 'Past runs' })).toBeNull();
    expect(screen.queryByTestId('past-runs-badge')).toBeNull();
  });

  it('hides the info and debug lines at first', () => {
    setRun(WorkflowRunStatus.Done, '', [{ name: 'SayHello_0', text: 'INFO: info line\nDEBUG: debug line\nplain output line' }]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('plain output line')).toBeTruthy();
    expect(screen.queryByText('INFO: info line')).toBeNull();
    expect(screen.queryByText('DEBUG: debug line')).toBeNull();
  });

  it('drops a filler card when the filter hides all its text, but keeps a task card', () => {
    setRun(WorkflowRunStatus.Done, '', [
      { name: 'SayHello_0', text: 'hello from hera\n' },
      { name: '__between__', text: 'INFO: scheduler line\nDEBUG: asking for work\n' },
      { name: 'Quiet_0', text: 'INFO: only info here\n' },
    ]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.getByText('hello from hera')).toBeTruthy();
    expect(screen.queryByText('between')).toBeNull();
    expect(screen.getByText('Quiet_0')).toBeTruthy();
  });

  it('treats the untagged lines of a filler as technical, so they start hidden', () => {
    setRun(WorkflowRunStatus.Done, '', [
      { name: '__preamble__', text: 'UserWarning: opened before fork\n' },
      { name: 'SayHello_0', text: 'hello from hera\n' },
    ]);
    render(<AppletRunLog workflowName="w" />);

    expect(screen.queryByText('UserWarning: opened before fork')).toBeNull();
    fireEvent.click(screen.getByText('Technical 2'));
    expect(screen.getByText('UserWarning: opened before fork')).toBeTruthy();
    fireEvent.click(screen.getByText('Technical 2'));
  });

  it('saves a filter change apart from the normal log filters', () => {
    const normalSaved = localStorage.getItem('hera-workflow-log-filters');
    setRun(WorkflowRunStatus.Done, '', [{ name: '__between__', text: 'INFO: info line\nplain output line' }]);
    render(<AppletRunLog workflowName="w" />);

    fireEvent.click(screen.getByText('Info 1'));

    expect(screen.getByText('INFO: info line')).toBeTruthy();
    expect(JSON.parse(localStorage.getItem('hera-applet-log-filters')!).state.visible.INFO).toBe(true);
    expect(localStorage.getItem('hera-workflow-log-filters')).toBe(normalSaved);
  });
});
