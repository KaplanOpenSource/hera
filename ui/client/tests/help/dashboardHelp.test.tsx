import { act, cleanup, render, screen } from '@testing-library/react';
import { MemoryRouter, Route, Routes } from 'react-router-dom';
import { afterEach, beforeEach, describe, expect, it, vi } from 'vitest';
import { Dashboard } from '../../src/Dashboard';
import { useProjectListStore } from '../../src/stores/useProjectListStore';
import { useProjectStore } from '../../src/stores/useProjectStore';
import { mockApiCall } from '../helpers/mockApiCall';

// Nothing is fetched, so the store stays as each test sets it.
vi.mock('../../src/io/FetchProjects', async (importOriginal) => ({
  ...await importOriginal<typeof import('../../src/io/FetchProjects')>(),
  FetchProjects: () => null,
}));
vi.mock('../../src/components/header/DashboardHeader', () => ({
  DashboardHeader: () => null,
}));

const WELCOME_TEXT = 'Choose a project or create a new one to start.';

const renderAt = async (path: string) => {
  await act(async () => { render(
    <MemoryRouter initialEntries={[path]}>
      <Routes>
        <Route path="/:projectName" element={<Dashboard />} />
      </Routes>
    </MemoryRouter>
  ); });
};

beforeEach(() => {
  mockApiCall().getJson.mockResolvedValue(null);
  useProjectStore.setState({ currProjectName: '* NONE *', currProject: null });
  useProjectListStore.setState({ projectNames: [{ name: 'ALPHA' }] });
});

afterEach(() => {
  cleanup();
});

describe('Dashboard help', () => {
  it('shows the welcome help for an unknown project', async () => {
    await renderAt('/NOPE');
    expect(screen.getByText(WELCOME_TEXT)).toBeDefined();
    expect(screen.queryByText('No project loaded')).toBeNull();
  });

  it('does not show the help while a project loads', async () => {
    await renderAt('/ALPHA');
    expect(screen.getByText('No project loaded')).toBeDefined();
    expect(screen.queryByText(WELCOME_TEXT)).toBeNull();
  });
});
