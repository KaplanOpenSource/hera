import { describe, it, expect, beforeEach, afterEach } from 'vitest';
import { act, cleanup, render, screen } from '@testing-library/react';
import { MemoryRouter, useLocation } from 'react-router-dom';
import { useShowDocument } from '../src/shared/useShowDocument';
import { NO_PROJECT, useProjectStore } from '../src/stores/useProjectStore';
import { useShowDocumentStore } from '../src/stores/useShowDocumentStore';

let show: (docOid: string) => void = () => {};

// Keeps the hook's call and prints the address.
const Probe = () => {
  show = useShowDocument();
  const location = useLocation();
  return (
    <div data-testid="path">
      {location.pathname}
    </div>
  );
};

beforeEach(() => {
  useProjectStore.setState({ currProjectName: 'my project' });
  useShowDocumentStore.setState({ request: null });
});

afterEach(() => {
  cleanup();
  useProjectStore.setState({ currProjectName: NO_PROJECT });
  useShowDocumentStore.setState({ request: null });
});

describe('useShowDocument', () => {
  it('sets the address and makes a request', () => {
    render(
      <MemoryRouter initialEntries={['/my%20project']}>
        <Probe />
      </MemoryRouter>
    );

    act(() => {
      show('d1');
    });

    expect(screen.getByTestId('path').textContent).toBe('/my%20project/d1');
    expect(useShowDocumentStore.getState().request).toEqual({ docOid: 'd1', seq: 1 });
  });

  it('makes a new request for a repeat', () => {
    render(
      <MemoryRouter initialEntries={['/my%20project']}>
        <Probe />
      </MemoryRouter>
    );

    act(() => {
      show('d1');
    });
    act(() => {
      show('d1');
    });

    expect(screen.getByTestId('path').textContent).toBe('/my%20project/d1');
    expect(useShowDocumentStore.getState().request).toEqual({ docOid: 'd1', seq: 2 });
  });
});
