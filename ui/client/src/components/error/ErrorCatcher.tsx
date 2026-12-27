import { Component, ErrorInfo, ReactNode } from 'react';
import { ErrorPage } from './ErrorPage';

type Crash = {
  error: unknown;
  time: Date;
  address: string;
};

type ErrorCatcherProps = {
  children: ReactNode;
};

type ErrorCatcherState = {
  crash: Crash | null;
  componentStack: string | null;
};

// Shows an error page if anything inside it crashes while drawing; React itself logs the error.
export class ErrorCatcher extends Component<ErrorCatcherProps, ErrorCatcherState> {
  state: ErrorCatcherState = { crash: null, componentStack: null };

  static getDerivedStateFromError(error: unknown): Partial<ErrorCatcherState> {
    return { crash: { error, time: new Date(), address: window.location.href } };
  }

  componentDidCatch(_error: unknown, info: ErrorInfo) {
    this.setState({ componentStack: info.componentStack ?? null });
  }

  render() {
    const { crash, componentStack } = this.state;
    if (!crash) {
      return this.props.children;
    }
    return (
      <ErrorPage
        error={crash.error}
        time={crash.time}
        address={crash.address}
        componentStack={componentStack}
      />
    );
  }
}
